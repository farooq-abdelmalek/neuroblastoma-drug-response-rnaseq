"""Verify flow cell and lane across all reads, exporting only aggregate counts."""
import argparse
import collections
import csv
import gzip
import io
from pathlib import Path
import re

from acquire_sra import check_fastq
from qc_check import ena, records
from review_qc import indexed, METRICS


def count_lanes(path, run, expected):
    counts = collections.Counter()
    token = b'@' + run.encode() + b'.'
    with gzip.open(path, 'rb') as stream:
        lines = io.BufferedReader(stream, buffer_size=1024**2)
        for header, _, _, _ in zip(lines, lines, lines, lines, strict=True):
            # Phase 4 validated four-line FASTQ structure. Parse the saved Illumina ID.
            if not header.startswith(token):
                raise ValueError(f'{run}: unexpected FASTQ accession')
            original = header.partition(b' ')[2].split(b':', 4)
            if len(original) != 5:
                raise ValueError(f'{run}: no usable Illumina ID')
            counts[tuple(original[:4])] += 1
            if len(counts) > 1024:
                raise ValueError(f'{run}: unexpected identifier diversity')
    ena.require(sum(counts.values()) == expected, f'{run}: read count mismatch')
    rows = []
    for key, n in sorted(counts.items()):
        fields = [x.decode('ascii') for x in key]
        ena.require(all(re.fullmatch(r'[A-Za-z0-9_-]+', x) for x in fields)
                    and fields[-1].isdigit(), f'{run}: invalid lane fields')
        rows.append([run, *fields, n])
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    metrics = indexed(METRICS.read_text(encoding='utf8'), 'run')
    raw = ena.ROOT.parent / 'data/GSE104526/raw'
    inputs = records()
    ena.require(set(inputs) == set(metrics) and len(inputs) == 16, 'Input mismatch')
    results = []
    matches = True
    for i, (run, report) in enumerate(sorted(inputs.items()), 1):
        print(f'[{i}/16] {run}: checking SHA-256 and every header', flush=True)
        path = raw / (run + '.fastq.gz')
        check_fastq(path, report)
        rows = count_lanes(path, run, report['fastq']['reads'])
        results.extend(rows)
        first = metrics[run]
        predicted = [first[x] for x in ('instrument', 'machine_run', 'flowcell', 'first_lane')]
        if len(rows) != 1 or rows[0][1:5] != predicted:
            matches = False
        for row in rows:
            print(*row, flush=True)
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter='\t', lineterminator='\n')
    writer.writerow(['run', 'instrument', 'machine_run', 'flowcell', 'lane', 'reads'])
    writer.writerows(results)
    with args.output.open('x', encoding='utf8', newline='') as handle:
        handle.write(buf.getvalue())
    print('Saved', args.output)
    ena.require(matches, 'Mixed or unexpected lanes detected. Review the counts before modeling.')
    print('PASS: all 16 libraries match their first-header assignments across all reads')


if __name__ == '__main__':
    main()
