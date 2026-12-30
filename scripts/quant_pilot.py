"""Single-library Salmon checks and pilot entry point for GSE104526."""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time

import audit_index as audit
import qc_check
from acquire_sra import check_fastq
from prepare_reference import core, require, GIB

b = audit.b
cap = b.cap
ROOT = core.ROOT
RUN = 'SRR6127388'
READS = ROOT.parent / 'data/GSE104526/raw' / (RUN + '.fastq.gz')
INDEX = b.pilot.REF / 'compact_decoy_v2' / b.NAME / 'idx'
MAP = b.pilot.REF / 'primary/tx2gene.tsv'
MOUNTS = ((INDEX, '/inputs/idx'), (READS, '/inputs/' + READS.name))
ARGS = ['quant', '-i', MOUNTS[0][1], '-l', 'A', '-r', MOUNTS[1][1], '-o', 'out',
        '-p', '4', '--fldMean', '150', '--fldSD', '20', '--validateMappings']
FILES = ('quant.sf', 'aux_info/meta_info.json', 'lib_format_counts.json', 'cmd_info.json')
CAP = 2 * GIB


def record(path, run=RUN):
    rows = [r for r in core.parse_tsv(path.read_text(encoding='utf8')) if r['run'] == run]
    require(len(rows) == 1, 'Expected one sample row')
    return rows[0]


def mounts(run):
    require(run in qc_check.records(), 'Run outside acquisition manifest')
    return (MOUNTS[0], (READS.with_name(run + '.fastq.gz'), f'/inputs/{run}.fastq.gz'))


def recipe(run=RUN):
    design = record(core.DESIGN, run)
    lane = record(ROOT / 'metadata/qc/lane_counts.tsv', run)
    fq = qc_check.records()[run]['fastq']
    require(int(design['spots']) == int(lane['reads']) == fq['reads']
            and fq['read_length'] == 50 and lane['lane'] in ('1', '2'), 'Library identity mismatch')
    if run == RUN:
        require(fq['reads'] == 19652946 and design['gsm'] == 'GSM2802847'
                and (design['drug'], design['hours'], lane['lane']) == ('HCI2509', '4', '1'),
                'Pilot identity mismatch')
    args = ARGS.copy()
    args[args.index('-r') + 1] = mounts(run)[1][1]
    return dict(run=run, gsm=design['gsm'], lane=lane['lane'], hours=design['hours'],
                drug=design['drug'], reads=fq['reads'], fastq_sha256=fq['sha256'],
                index_report_sha256=audit.PIN, salmon=b.pilot.IMAGES['salmon'],
                map_sha256=audit.g.load('primary_report')['products']['tx2gene.tsv'],
                args=args, nextflow='26.04.9', runtime_sha256=b.digest(b.pilot.SALMON_RUNTIME),
                revision=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip())


def fingerprint(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


def verify_inputs(data):
    require(cap.HOST.is_mount() and cap.space(ROOT) >= 36 * GIB,
            'Need 36 GiB free on Ubuntu and the mounted C: volume')
    run = data['run']
    reads = mounts(run)[1][0]
    require(all(p.resolve() == p for p in (INDEX, MAP, reads)), 'Redirected input')
    require(b.digest(b.pilot.META / 'salmon_index.json') == audit.PIN, 'Index report changed')
    report = audit.g.load('salmon_index')
    audit.check(report)
    require(b.inventory(INDEX) == report['files'] and b.digest(MAP) == data['map_sha256'],
            'Index or transcript map changed')
    check_fastq(reads, qc_check.records()[run])
    print(f"PASS: {run}, {data['reads']:,} reads, map and all 12 index files", flush=True)


def metrics(meta, lib, reads, decoys):
    fmt = lib['expected_format']
    require(meta['salmon_version'] == '1.12.0' and meta['num_decoy_targets'] == decoys
            and not meta.get('quant_errors'), 'Unexpected Salmon build, index or errors')
    require(fmt in ('U', 'SF', 'SR') and meta['library_types'] == [fmt]
            and meta['num_libraries'] == 1, 'Review inferred library type')
    n, m, d = (meta[key] for key in ('num_processed', 'num_mapped', 'num_decoy_fragments'))
    compatible = lib['num_compatible_fragments']
    require(all(type(x) is int and x >= 0 for x in (n, m, d, compatible))
            and n == reads and m > 0 and m + d <= n and lib['num_assigned_fragments'] == m
            and compatible <= m, 'Unexpected read accounting')
    bias = lib['strand_mapping_bias']
    require(0 <= bias <= 1 and abs(meta['percent_mapped'] - 100*m/n) < 0.01
            and abs(lib['compatible_fragment_ratio'] - compatible/m) < 1e-5,
            'Invalid mapping or compatibility ratio')
    return dict(processed=n, mapped=m, mapped_percent=round(100*m/n, 4), decoy=d,
                remaining=n-m-d, inferred=fmt, compatible=compatible,
                compatible_percent=round(100*compatible/m, 4), strand_mapping_bias=bias,
                format_counts={key: lib.get(key) for key in ('SF', 'SR')})


def estimates(path, sizes):
    remaining = sizes.copy()
    tpm_total = counts = 0.0
    positive = 0
    with path.open(encoding='utf8') as stream:
        rows = csv.reader(stream, delimiter='\t')
        require(next(rows, []) == ['Name', 'Length', 'EffectiveLength', 'TPM', 'NumReads'],
                'Unexpected quant.sf header')
        for name, length, effective, tpm, count in rows:
            require(remaining.pop(name, None) == int(length), 'Unknown, repeated or resized target: ' + name)
            eff, t, c = float(effective), float(tpm), float(count)
            require(all(math.isfinite(x) and x >= 0 for x in (eff, t, c)) and eff > 0,
                    'Invalid abundance or effective length: ' + name)
            tpm_total += t
            counts += c
            positive += c > 0
    require(not remaining, 'Missing transcript IDs')
    require(abs(tpm_total - 1e6) < 1 and counts > 0, 'Invalid abundance totals')
    return dict(targets=len(sizes), positive_estimates=positive, sum_TPM=round(tpm_total, 5),
                sum_NumReads=round(counts, 5))


def review(folder, data):
    report = json.loads((folder / 'run.json').read_text())
    step = report['steps']['quant']
    require(report['status'] == 'quantified' and report['recipe'] == data
            and step['command'] == ['salmon', *data.get('args', ARGS)]
            and step['exit_code'] == 0 and not step['oom_killed'] and 'stop' not in step
            and 0 < (step['peak_bytes'] or 0) <= 8 * GIB and step['max_observed_scratch'] < CAP,
            'Quantification recipe or resource mismatch')
    out = folder / 'out'
    require(report['files'] == {key: b.digest(out / key) for key in FILES}, 'Output checksum mismatch')
    meta = json.loads((out / FILES[1]).read_text())
    lib = json.loads((out / FILES[2]).read_text())
    report['metadata'] = {k: meta.get(k) for k in ('salmon_version', 'library_types', 'num_processed',
                          'num_mapped', 'num_decoy_fragments', 'num_decoy_targets', 'percent_mapped')}
    report['format'] = lib
    print(json.dumps(report['metadata']), flush=True)
    print(json.dumps(lib), flush=True)
    decoys = audit.g.load('salmon_index')['targets']['indexed_decoys']
    report['mapping'] = metrics(meta, lib, data['reads'], decoys)
    sizes = b.v.shard.query_lengths(MAP)
    require(len(sizes) == audit.g.load('salmon_index')['targets']['expected'], 'Wrong map size')
    report['estimates'] = estimates(out / 'quant.sf', sizes)
    report['status'] = 'pilot_verified_pending_review'
    print(json.dumps(report['mapping']))
    print(json.dumps(report['estimates']))
    print(f"Salmon: {step['seconds']} s, peak {step['peak_bytes']/GIB:.2f} GiB")
    return report


def run(folder, data, budget=cap.BUDGET):
    folder.mkdir()
    report = dict(recipe=data, started=core.utc(), steps={}, status='incomplete')
    try:
        cap.bounded(folder, 'quant', data.get('args', ARGS), report, time.monotonic() + budget,
                    readonly=mounts(data.get('run', RUN)), scratch=CAP)
        report['files'] = {key: b.digest(folder / 'out' / key) for key in FILES}
        report['status'] = 'quantified'
    finally:
        report['finished'] = core.utc()
        (folder / 'run.json').write_text(json.dumps(report, indent=2) + '\n')


def main():
    mode, arg = sys.argv[1:]
    data = recipe()
    if mode == 'prepare':
        verify_inputs(data)
        subprocess.run(['docker', 'image', 'inspect', data['salmon']['image']],
                       check=True, stdout=subprocess.DEVNULL)
        Path(arg).write_text(fingerprint(data) + '\n')
    elif mode == 'run':
        require(arg == fingerprint(data), 'Changed pilot inputs or revision')
        verify_inputs(data)
        run(Path.cwd() / RUN, data)
    elif mode == 'review':
        base = Path(arg)
        require(b.digest(MAP) == data['map_sha256'], 'Changed transcript map')
        summary = review(base / RUN, data)
        (base / 'summary.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
        print('PASS: one library verified. Review mapping rate, inferred library type, strand balance and peak memory in summary.json before running the batch.')
    else:
        raise ValueError('Expected prepare, run or review')


if __name__ == '__main__':
    main()
