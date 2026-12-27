"""Resume the primary 150 bp quantification from verified, per-library checkpoints."""
import argparse
import contextlib
import csv
import heapq
import io
import json
from pathlib import Path
import shutil
import signal
import subprocess
import tempfile

import quant_pilot as q
from prepare_reference import require

ARCHIVE = q.ROOT / 'metadata/quantification/pilot.json'
PIN = '7fb78916d1c8b06c05945dedf01e04c00089768aa0e3e2382b08d56d453ded48'
PILOT_REV = '53ea96206f517b18615115045e6a2bb04992808f'
RESULTS = q.ROOT.parent / 'results/GSE104526'
BASE = RESULTS / 'quant_primary'
BUDGET = 1800
RUNS = tuple(f'SRR{i}' for i in range(6127388, 6127404))


def check_counts(report):
    m, e = report['mapping'], report['estimates']
    # Sum of 3-decimal rounded counts allows at most half a unit per output row.
    require(abs(e['sum_NumReads'] - m['mapped']) <= 0.0005*e['targets'] + 0.01,
            'Estimated count total differs from mapped fragments')
    require(0 < e['positive_estimates'] <= e['targets'] == 646577
            and abs(e['sum_TPM'] - 1e6) < 1, 'Unexpected transcript estimates')
    lib = report['format']
    require(lib['read_files'].strip(' []') == report['recipe']['args'][6],
            'Format evidence belongs to another FASTQ')
    if m['inferred'] == 'U':
        sf, sr = lib['SF'], lib['SR']
        require(sf >= 0 and sr >= 0 and sf + sr > 0
                and abs(sf/(sf+sr) - m['strand_mapping_bias']) < 1e-6,
                'Cannot reconcile the unstranded mapping balance')


def pilot():
    require(q.b.digest(ARCHIVE) == PIN, 'Changed pilot evidence')
    report = json.loads(ARCHIVE.read_text())
    recipe = dict(q.recipe(), revision=PILOT_REV)
    require(report['recipe'] == recipe and report['status'] == 'pilot_verified_pending_review',
            'Pilot recipe mismatch')
    meta = dict(report['metadata'], num_libraries=1)
    require(q.metrics(meta, report['format'], recipe['reads'], 90085) == report['mapping']
            and report['mapping']['inferred'] == 'U', 'Pilot metrics mismatch')
    check_counts(report)
    return report


def checked(folder, data):
    require(folder.resolve() == folder and folder.is_dir(), 'Missing or redirected output')
    with contextlib.redirect_stdout(io.StringIO()):
        result = q.review(folder, data)
    check_counts(result)
    return result


def require_consistent(report):
    m = report['mapping']
    require(m['inferred'] == 'U',
            f"{report['recipe']['run']}: strand conflict ({m['inferred']}). Review before continuing.")


def saved(folder, data):
    report = checked(folder, data)
    report['status'] = 'library_verified_pending_review'
    require(json.loads((folder / 'summary.json').read_text()) == report, 'Checkpoint changed')
    require_consistent(report)
    return report


def write_json(path, value):
    with path.open('x', encoding='utf8') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def import_pilot(archived):
    dest = BASE / q.RUN
    if not dest.exists():
        matches = [p.parent / q.RUN for p in (RESULTS / 'quant_pilot').glob('run.*/summary.json')
                   if q.b.digest(p) == PIN]
        require(len(matches) == 1, 'Expected one verified WSL pilot summary')
        source = matches[0]
        require(checked(source, archived['recipe']) == archived, 'Pilot output differs from archive')
        # Copy just the provenance and the four hashed artifacts. Leave the pilot intact.
        with tempfile.TemporaryDirectory(dir=BASE, prefix='.import-') as tmp:
            stage = Path(tmp) / q.RUN
            (stage / 'out/aux_info').mkdir(parents=True)
            for name in ['run.json', *['out/' + f for f in q.FILES]]:
                shutil.copyfile(source / name, stage / name)
            require(checked(stage, archived['recipe']) == archived, 'Pilot copy mismatch')
            stage.rename(dest)
    require(checked(dest, archived['recipe']) == archived, 'Saved pilot changed')
    return archived


def describe(report):
    m = report['mapping']
    step = report['steps']['quant']
    print(f"{report['recipe']['run']}  {m['mapped_percent']:6.2f}% mapped  "
          f"{m['inferred']}  {m['strand_mapping_bias']:.4f} strand balance  "
          f"{step['seconds']:.0f} s  {step['peak_bytes']/q.GIB:.2f} GiB", flush=True)


def inventory():
    require(BASE.resolve() == BASE, 'Unexpected output path')
    BASE.mkdir(parents=True, exist_ok=True)
    require(set(q.qc_check.records()) == set(RUNS)
            and {p.name for p in BASE.glob('SRR*')} <= set(RUNS), 'Unexpected run set')
    archived = pilot()
    q.verify_inputs(archived['recipe'])
    reports = {q.RUN: import_pilot(archived)}
    for run in RUNS[1:]:
        folder = BASE / run
        require(not folder.is_symlink(), 'Redirected run folder')
        if folder.exists():
            reports[run] = saved(folder, q.recipe(run))
    for report in reports.values():
        describe(report)
    return reports


def pending(reports, limit):
    require(q.RUN in reports and set(reports) <= set(RUNS) and 1 <= limit <= 15, 'Invalid batch')
    return [run for run in RUNS[1:] if run not in reports][:limit]


def prepare(session, limit):
    reports = inventory()
    jobs = pending(reports, limit)
    if jobs:
        subprocess.run(['docker', 'image', 'inspect', q.b.pilot.IMAGES['salmon']['image']],
                       check=True, stdout=subprocess.DEVNULL)
    print(f'{len(reports)}/16 verified. Scheduling {len(jobs)} sequential Salmon tasks.', flush=True)
    (session / 'jobs.txt').write_text(','.join(jobs))
    write_json(session / 'expected.json', sorted([*reports, *jobs]))


def task(run):
    require(run in RUNS[1:], 'Expected a non-pilot study run')
    require(BASE.is_dir() and BASE.resolve() == BASE and not (BASE / run).exists(),
            'Missing primary folder or run already exists')
    pilot()
    data = q.recipe(run)
    q.verify_inputs(data)
    local = Path.cwd() / run
    require(local.parent.stat().st_dev == BASE.stat().st_dev, 'Need one WSL filesystem')
    signal.signal(signal.SIGTERM, raise_stop)
    q.run(local, data, budget=BUDGET)
    report = checked(local, data)
    report['status'] = 'library_verified_pending_review'
    write_json(local / 'summary.json', report)
    local.rename(BASE / run)
    describe(report)
    require_consistent(report)
    write_json(Path('receipt.json'), report)


def raise_stop(*_):
    raise SystemExit('Task interrupted')


def concentration(path, expected):
    """Descriptive transcript concentration, without exporting any identifiers."""
    with path.open(encoding='utf8') as stream:
        counts = (float(row['NumReads']) for row in csv.DictReader(stream, delimiter='\t'))
        top = heapq.nlargest(100, counts)
    require(expected > 0 and sum(top) <= expected + 0.001, 'Unexpected concentration denominator')
    return {f'top_{n}_percent': round(100 * sum(top[:n]) / expected, 5) for n in (10, 100)}


def finish(session):
    reports = inventory()
    require(sorted(reports) == json.loads((session / 'expected.json').read_text()),
            'Missing or unexpected completed runs')
    reads = sum(r['mapping']['processed'] for r in reports.values())
    complete = len(reports) == len(RUNS)
    if complete:
        require(reads == 340194313, 'Unexpected study read total')
    status = 'primary_verified_pending_review' if complete else 'paused'
    shares = {run: concentration(BASE / run / 'out/quant.sf', r['estimates']['sum_NumReads'])
              for run, r in reports.items()}
    write_json(session / 'summary.json', dict(status=status, processed=reads, reports=reports,
                                             transcript_concentration=shares))
    print(f"{'PASS' if complete else 'PAUSED'}: {len(reports)}/16 primary outputs verified, "
          f"{reads:,} reads. No treatment comparisons.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['prepare', 'task', 'finish'])
    parser.add_argument('arg')
    parser.add_argument('--limit', type=int, default=15, choices=range(1, 16))
    args = parser.parse_args()
    if args.mode == 'prepare':
        prepare(Path(args.arg), args.limit)
    elif args.mode == 'task':
        task(args.arg)
    else:
        finish(Path(args.arg))
