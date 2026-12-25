"""Reconcile FastQC ZIPs, MultiQC and sample metadata for the SE50 experiment."""
import argparse
import csv
import io
import json
import zipfile
from pathlib import Path

import acquire_fastq as ena

METRICS = ena.ROOT / 'metadata/qc/raw_metrics.tsv'


def indexed(text, key):
    return ena.by_run(list(csv.DictReader(io.StringIO(text), delimiter='\t')), key)


def summarize(bundle):
    design = indexed(ena.DESIGN.read_text(encoding="utf8"), 'run')
    ena.require(bundle.testzip() is None, "Damaged QC evidence")
    headers = indexed(bundle.read('first_headers.tsv').decode(), 'run')
    statuses = json.loads(bundle.read('batch/module_status.json'))
    tables = [p for p in bundle.namelist() if p.endswith(('multiqc_fastqc.txt', 'multiqc_fastqc.tsv'))]
    ena.require(len(tables) == 1, "Ambiguous MultiQC table")
    mq = indexed(bundle.read(tables[0]).decode(), 'Sample')
    expected = {f'batch/fastqc/{r}_fastqc.zip' for r in design}
    observed = [p for p in bundle.namelist() if p.startswith('batch/fastqc/') and p.endswith('.zip')]
    ena.require(sorted(observed) == sorted(expected) and len(design) == 16 and
                set(design) == set(mq) == set(headers) == set(statuses), "Mismatched reports")
    for tool in ('fastqc', 'multiqc'):
        name = tool + '.image'
        ena.require(bundle.read(name).decode().strip() == (METRICS.parent / name).read_text().strip(),
                    "Image digest mismatch")
    for run, sample in design.items():
        with zipfile.ZipFile(io.BytesIO(bundle.read(f'batch/fastqc/{run}_fastqc.zip'))) as inner:
            ena.require(inner.testzip() is None, f"{run}: bad ZIP")
            data = inner.read(f'{run}_fastqc/fastqc_data.txt').decode()
        modules = {}
        flags = {}
        for section in data.split('>>END_MODULE'):
            if '>>' not in section:
                continue
            head, *lines = section.split('>>')[1].strip().splitlines()
            title, status = head.split('\t')
            ena.require(title not in modules and mq[run][title.lower().replace(" ", "_")] == status,
                        f"{run}: flag mismatch {title}")
            flags[title] = status
            modules[title] = [line.split('\t') for line in lines if not line.startswith('#')]
        ena.require(len(flags) == 11 and [f'>>{k}\t{v}' for k, v in flags.items()] == statuses[run],
                    f"{run}: module mismatch")
        b = dict(modules['Basic Statistics'])
        ena.require(b['Filename'] == mq[run]['Filename'] == run + '.fastq.gz'
                    and int(sample['spots']) == int(b['Total Sequences']) == float(mq[run]['Total Sequences'])
                    and int(b['Sequence length']) == float(mq[run]['Sequence length']) == 50
                    and float(b['%GC']) == float(mq[run]['%GC'])
                    and b['Encoding'] == mq[run]['Encoding'] == 'Sanger / Illumina 1.9', "Basic statistics mismatch")
        dedup = float(data.split('#Total Deduplicated Percentage\t')[1].splitlines()[0])
        ena.require(abs(dedup - float(mq[run]['total_deduplicated_percentage'])) < 1e-6,
                    f"{run}: duplication mismatch")
        def numeric(name):
            return [list(map(float, r)) for r in modules[name]]
        qual = numeric('Per base sequence quality')
        content = numeric('Per base sequence content')
        tiles = numeric('Per tile sequence quality')
        adapters = numeric('Adapter Content')
        for table in (qual, content):
            ena.require([x[0] for x in table] == list(range(1, 51)), "Expected 50 individual cycles")
        ena.require(len(tiles) == 4800 and len({(i, j) for i, j, _ in tiles}) == 4800,
                    "Unexpected tile layout")
        tile, cycle, delta = min(tiles, key=lambda x: x[2])
        gaps = [max(abs(g-c), abs(a-t)) for _, g, a, t, c in content]
        header = headers[run]['header'].split()
        ena.require(header[0] == '@' + run + '.1', "First read ID mismatch")
        instrument, machine_run, flowcell, lane, *_ = header[1].split(':')
        yield dict(run=run, group=sample['geo_title'], reads=sample['spots'], gc_pct=b['%GC'],
                   instrument=instrument, machine_run=machine_run, flowcell=flowcell, first_lane=lane,
                   duplication_pct=round(100-dedup, 4), duplication_flag=flags['Sequence Duplication Levels'],
                   min_median_q=min(x[2] for x in qual), min_last5_median_q=min(x[2] for x in qual[-5:]),
                   min_last5_lower_quartile_q=min(x[3] for x in qual[-5:]),
                   pct_reads_mean_below_q20=round(100*sum(n for q, n in numeric('Per sequence quality scores')
                                                         if q < 20)/int(sample['spots']), 4),
                   max_n_pct=round(max(x[1] for x in numeric('Per base N content')), 5),
                   max_adapter_pct=round(max(max(x[1:5]) for x in adapters), 6),
                   max_polya_pct=round(max(x[5] for x in adapters), 5),
                   max_polyg_pct=round(max(x[6] for x in adapters), 5),
                   max_gap_1_12_pp=round(max(gaps[:12]), 3), max_gap_13_50_pp=round(max(gaps[12:]), 3),
                   max_gap_cycle=gaps.index(max(gaps))+1, tile_flag=flags['Per tile sequence quality'],
                   worst_tile=int(tile), worst_cycle=int(cycle), worst_delta_q=round(delta, 3),
                   cells_below_minus5=sum(x[2] < -5 for x in tiles),
                   cells_below_minus10=sum(x[2] < -10 for x in tiles))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bundle', type=Path)
    parser.add_argument('--out', type=Path, help='Create a new TSV, otherwise compare to tracked metrics')
    args = parser.parse_args()
    with zipfile.ZipFile(args.bundle) as evidence:
        rows = list(summarize(evidence))
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    if args.out:
        with args.out.open('x', encoding='utf8', newline='') as handle:
            handle.write(buf.getvalue())
    else:
        ena.require(METRICS.read_text(encoding='utf8') == buf.getvalue(), "QC table changed")
    print("PASS: 16 FastQC reports reconciled with MultiQC and design")
