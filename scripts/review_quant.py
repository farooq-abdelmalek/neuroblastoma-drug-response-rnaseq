"""Audit primary Salmon evidence offline or verify all 16 installed sample outputs."""
import argparse
from collections import Counter
import csv
import io
import json
import re

import quant_batch as batch
from prepare_reference import require

q = batch.q
ARCHIVE = batch.ARCHIVE.with_name('primary.json')
TABLE = ARCHIVE.with_name('primary_qc.tsv')
PIN = '0f6a2403964c280c1c105abfecaec5a3678edc984ca918fe41dc5aea3b961590'
REV = '3653d1d3c4f09e10b9669208d634b87b57dd89cc'


def load():
    require(q.b.digest(ARCHIVE) == PIN, 'Changed primary report')
    return json.loads(ARCHIVE.read_text())


def check(data):
    reports, shares = data['reports'], data['transcript_concentration']
    require(data['status'] == 'primary_verified_pending_review'
            and set(reports) == set(shares) == set(batch.RUNS), 'Incomplete primary cohort')
    require(reports[q.RUN] == batch.pilot(), 'Changed pilot')
    require(q.b.digest(q.b.pilot.META / 'salmon_index.json') == q.audit.PIN, 'Changed index report')
    qc = q.core.by_run(q.core.parse_tsv((q.ROOT / 'metadata/qc/raw_metrics.tsv').read_text()), 'run')
    require(set(qc) == set(reports), 'QC run set differs')
    rows = []
    for run in batch.RUNS:
        r = reports[run]
        recipe = dict(q.recipe(run), revision=batch.PILOT_REV if run == q.RUN else REV)
        step = r['steps']['quant']
        state = 'pilot' if run == q.RUN else 'library'
        require(r['recipe'] == recipe and r['status'] == state + '_verified_pending_review'
                and step['command'] == ['salmon', *recipe['args']], 'Different recipe for ' + run)
        require(step['exit_code'] == 0 and not step['oom_killed'] and 'stop' not in step
                and 0 < step['peak_bytes'] <= 8*q.GIB and step['seconds'] > 0
                and 0 < step['max_observed_scratch'] < q.CAP, 'Resource or exit error for ' + run)
        require(set(r['files']) == set(q.FILES) and all(re.fullmatch('[a-f0-9]{64}', v)
                for v in r['files'].values()), 'Invalid output inventory')
        m = q.metrics(dict(r['metadata'], num_libraries=1), r['format'], recipe['reads'], 90085)
        require(m == r['mapping'], 'Different mapping totals for ' + run)
        batch.check_counts(r)
        batch.require_consistent(r)
        c = shares[run]
        require(0 < c['top_10_percent'] <= c['top_100_percent'] <= 100, 'Invalid concentration')
        design = q.record(q.core.DESIGN, run)
        require(qc[run]['first_lane'] == recipe['lane'] and int(qc[run]['reads']) == m['processed']
                and qc[run]['group'] == design['geo_title'], 'Raw QC identity mismatch')
        rows.append(dict(run=run, gsm=recipe['gsm'], hours=int(recipe['hours']), drug=recipe['drug'],
                         lane=int(recipe['lane']), replicate=int(design['label']), reads=m['processed'],
                         mapped=m['mapped'], decoy=m['decoy'], remaining=m['remaining'],
                         mapped_pct=m['mapped_percent'], decoy_pct=round(100*m['decoy']/m['processed'], 5),
                         inferred=m['inferred'], forward_mapping_pct=round(100*m['strand_mapping_bias'], 5),
                         compatible_pct=m['compatible_percent'], duplication_pct=float(qc[run]['duplication_pct']),
                         positive_transcripts=r['estimates']['positive_estimates'],
                         top10_pct=c['top_10_percent'], top100_pct=c['top_100_percent'],
                         seconds=step['seconds'], peak_bytes=step['peak_bytes']))
    groups = Counter((r['hours'], r['drug'], r['lane']) for r in rows)
    require(groups == {(h,d,l): 2 for h in (4,24) for d in ('DMSO','HCI2509') for l in (1,2)}
            and len({r['files']['quant.sf'] for r in reports.values()}) == 16
            and len({r['gsm'] for r in rows}) == 16, 'Unexpected design or duplicate estimates')
    require(sum(r['reads'] for r in rows) == data['processed'] == 340194313, 'Unexpected read total')
    return rows


def table(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def local(data):
    require(q.b.digest(q.MAP) == batch.pilot()['recipe']['map_sha256'], 'Changed transcript map')
    for run in batch.RUNS:
        folder = batch.BASE / run
        r = data['reports'][run]
        actual = (batch.checked if run == q.RUN else batch.saved)(folder, r['recipe'])
        require(actual == r, 'Changed report for ' + run)
        shares = batch.concentration(folder / 'out/quant.sf', actual['estimates']['sum_NumReads'])
        require(shares == data['transcript_concentration'][run], 'Changed concentration for ' + run)
        print(f'{run}: output files, transcript rows and concentration verified', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local', action='store_true', help='Also verify WSL outputs read-only')
    parser.add_argument('--write-table', action='store_true', help='Create the table once')
    args = parser.parse_args()
    data = load()
    rows = check(data)
    if args.write_table:
        with TABLE.open('x', encoding='utf8', newline='') as stream:
            stream.write(table(rows))
    require(TABLE.read_text(encoding='utf8') == table(rows), 'QC table differs from report')
    if args.local:
        local(data)
    for k in ('mapped', 'decoy', 'remaining'):
        n = sum(r[k] for r in rows)
        print(f"{k}: {n:,} ({100*n/data['processed']:.3f}%)")
    print('PASS: 16 libraries, 340,194,313 reads. No gene-level tests.')


if __name__ == '__main__':
    main()
