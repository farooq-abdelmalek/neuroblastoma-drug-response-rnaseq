"""Verify the frozen quantifications and summarize sample QC without any gene statistics."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import subprocess

import review_quant as review
from prepare_reference import require

q = review.q
ROOT = q.ROOT
RUNS = list(review.batch.RUNS)
LOCK = ROOT/'metadata/gene_qc/images.json'
OUT = ROOT.parent/'results/GSE104526/gene_qc'
ARTIFACTS = ('imported/genes.rds', 'imported/session.txt', 'imported/import.tsv', 'imported/import.log',
             'qc/gene_filter.tsv', 'qc/coding_normalized.rds', 'qc/blind_vst.rds', 'qc/variable_genes.txt',
             'qc/pca500.tsv', 'qc/pca_all.tsv', 'qc/variance.tsv', 'qc/samples.tsv', 'qc/qc.log',
             'qc/correlation.tsv', 'qc/distance.tsv', 'qc/session.txt', 'trace.tsv', 'nextflow.version',
             'qc/peak.txt', 'imported/peak.txt')


def images():
    pins = json.loads(LOCK.read_text())
    for name in ('tximport', 'deseq2'):
        require(re.fullmatch('quay.io/biocontainers/bioconductor-' + name + '@sha256:[0-9a-f]{64}',
                             pins[name]['image']), 'Unpinned package image')
    return pins


def prepare(folder):
    require(q.cap.HOST.is_mount() and q.cap.space(folder) >= 38*q.GIB,
            'Need 38 GiB free on Ubuntu and C: including the 30 GiB reserve')
    data = review.load()
    rows = review.check(data)
    require(review.TABLE.read_text() == review.table(rows), 'Changed QC table')
    require(q.MAP.resolve() == q.MAP and q.b.digest(q.MAP) == data['reports'][q.RUN]['recipe']['map_sha256'],
            'Changed transcript map')
    primary = review.batch.BASE
    require(primary.resolve() == primary and {p.name for p in primary.glob('SRR*')} == set(RUNS),
            'Unexpected input directory or run set')
    for run in RUNS:
        path = primary/run/'out/quant.sf'
        require(path.resolve() == path and q.b.digest(path) == data['reports'][run]['files']['quant.sf'],
                'Changed Salmon output: ' + run)
    revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()
    receipt = dict(revision=revision, images=images(), primary_report_sha256=review.PIN,
                   map_sha256=q.b.digest(q.MAP), table_sha256=q.b.digest(review.TABLE),
                   code_sha256=q.b.digest(ROOT/'scripts/gene_qc.R'), nextflow='26.04.9')
    review.batch.write_json(folder/'inputs.json', receipt)
    for name, item in receipt['images'].items():
        (folder/(name+'.image')).write_text(item['image']+'\n')
    print('PASS: 16 quant.sf checksums, frozen transcript map, run identities and disk space')


def read_table(path, ids=RUNS):
    with path.open(encoding='utf8') as stream:
        reader = csv.DictReader(stream, delimiter='\t')
        rows = list(reader)
        require(rows and len(reader.fieldnames) == len(set(reader.fieldnames)), 'Invalid header')
    if ids is not None:
        require([r['run'] for r in rows] == ids, 'Sample order mismatch: ' + path.name)
    for r in rows:
        require(None not in r and all(math.isfinite(float(v)) for k,v in r.items() if k != 'run'),
                'Nonfinite values: ' + path.name)
    return rows


def matrix(rows, kind, ids=RUNS):
    corr = kind == 'correlation'
    require([r['run'] for r in rows] == ids and all(list(r) == ['run', *ids] for r in rows),
            'Matrix order mismatch')
    values = [[float(r[k]) for k in ids] for r in rows]
    for i, row in enumerate(values):
        for j, x in enumerate(row):
            require(abs(x-values[j][i]) < 1e-8, 'Asymmetric matrix')
            if i == j:
                require(abs(x-int(corr)) < 1e-8, 'Invalid diagonal')
            else:
                require(-1 <= x <= 1 if corr else x > 0, 'Invalid distance or correlation')
    return values


def verify_pca(scores, pct):
    require(len(pct) == len(scores) and min(pct) >= 0 and abs(sum(pct)-100) < 1e-6,
            'Invalid PCA variance total')
    require(all(a >= b for a,b in zip(pct, pct[1:])), 'Unexpected PCA ordering')
    for i in range(1,6):
        x = [float(r['PC'+str(i)]) for r in scores]
        require(abs(sum(x)) < 1e-5 and sum(z*z for z in x) > 0, 'Uncentered or empty component')


def finish(folder):
    hashes = {name:q.b.digest(folder/name) for name in ARTIFACTS}
    inputs = json.loads((folder/'inputs.json').read_text())
    qc = folder/'qc'
    peaks = {key:int((folder/key/'peak.txt').read_text()) for key in ('imported','qc')}
    require(all(0 < n <= 8*q.GIB for n in peaks.values()), 'Memory check failed')
    imports = read_table(folder/'imported/import.tsv')
    samples = read_table(qc/'samples.tsv')
    primary = review.load()['reports']
    with (qc/'gene_filter.tsv').open() as stream:
        genes = list(csv.DictReader(stream,delimiter='\t'))
    retained = {g['gene_id'] for g in genes if g['decision']=='retained'}
    require(len(genes)==len({g['gene_id'] for g in genes})==78941 and
            sum(g['gene_type']=='protein_coding' for g in genes)==20131 and
            all(g['decision'] in ('retained','zero_after_rounding') if g['gene_type']=='protein_coding'
                else g['decision']=='noncoding' for g in genes), 'Invalid gene audit trail')
    top = set((qc/'variable_genes.txt').read_text().splitlines())
    require(len(top)==500 and top <= retained, 'Unexpected variable genes')
    for a,s in zip(imports,samples):
        r = primary[a['run']]
        require(int(a['mapped'])==r['mapping']['mapped'] and
                abs(float(a['estimated'])-r['estimates']['sum_NumReads']) < 0.001,
                'Gene totals differ from transcript totals')
        require(int(s['coding_retained'])==len(retained)==20131-int(s['coding_zero']) and
                0 < int(s['coding_ge10']) <= int(s['coding_positive']) <= len(retained)
                and float(s['library_factor']) > 0 and 0 < float(s['top100_coding_pct']) <= 100,
                'Invalid coding gene summary')
    variance = read_table(qc/'variance.tsv', None)
    scores = {}
    for key, field in [('pca500','top500_pct'), ('pca_all','all_pct')]:
        scores[key] = read_table(qc/(key+'.tsv'))
        verify_pca(scores[key], [float(v[field]) for v in variance])
    matrices = {key:matrix(read_table(qc/(key+'.tsv')), key) for key in ('correlation','distance')}
    logs = {name:(folder/name).read_text(errors='replace')[-6000:]
            for name in ('imported/import.log','qc/qc.log','imported/session.txt','qc/session.txt')}
    report = dict(status='sample_qc_pending_review', inputs=inputs, files=hashes, peak_bytes=peaks,
                  imports=imports, samples=samples, variance=variance, scores=scores, matrices=matrices,
                  logs=logs, runs=RUNS)
    review.batch.write_json(folder/'review.json', report)
    print(f"PASS: {len(retained):,} coding genes retained after rounding, {20131-len(retained):,} all-zero")
    print('Top 500 PC1/PC2 (%)', [round(float(v['top500_pct']),2) for v in variance[:2]])
    print('PASS: all 16 sample profiles reconciled. No differential tests or exclusions.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['prepare','finish'])
    parser.add_argument('folder', type=Path)
    args = parser.parse_args()
    require(args.folder.is_dir() and args.folder.resolve()==args.folder and args.folder.parent==OUT,
            'Unexpected sample QC directory')
    (prepare if args.mode=='prepare' else finish)(args.folder)
