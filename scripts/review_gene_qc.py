"""Audit the archived import, sample matrices and PCA without fitting a model."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import correlation, median

import check_gene_qc as g
from prepare_reference import require

ARCHIVE = g.LOCK.with_name('review.json')
PIN = 'fb7e6de24f859b9d941ff8b2c267b6c0f63b716e2d38742d97761a94e08ac84e'
REV = '5475c7bcc9a0aa6536ecbd8b9a20d189057b229b'
digest = g.q.b.digest
N = len(g.RUNS)


def load():
    require(digest(ARCHIVE) == PIN, 'Changed QC archive')
    return json.loads(ARCHIVE.read_text())


def check_axes(a, dist):
    # Recover the centered sample Gram matrix from squared Euclidean distances.
    means = [sum(x*x for x in row)/N for row in dist]
    grand = sum(means)/N
    gram = [[(means[i]+means[j]-grand-x*x)/2 for j,x in enumerate(row)]
            for i,row in enumerate(dist)]
    trace = sum(row[i] for i,row in enumerate(gram))
    require(trace > 0 and [int(r['component']) for r in a['variance']]==list(range(1,N+1)),
            'Invalid variance table')
    axes = {}
    for key,field in [('pca500','top500_pct'),('pca_all','all_pct')]:
        scores = a['scores'][key]
        pct = [float(v[field]) for v in a['variance']]
        require([s['run'] for s in scores]==g.RUNS, 'PCA order changed')
        g.verify_pca(scores,pct)
        vectors = []
        for j in range(5):
            v = [float(s[f'PC{j+1}']) for s in scores]
            ss = sum(x*x for x in v)
            require(all(abs(sum(x*y for x,y in zip(v,w))) < 1e-6 for w in vectors),
                    'Non-orthogonal components')
            vectors.append(v)
            if j == 0:
                scale = ss*100/pct[j]
            require(abs(ss*100/scale-pct[j]) < 1e-7, 'Score variance mismatch')
            if key == 'pca_all':
                require(abs(scale-trace) < 1e-5 and
                        all(abs(sum(x*y for x,y in zip(row,v))-ss*v[i]) < 1e-4
                            for i,row in enumerate(gram)), 'PCA inconsistent with sample distances')
        axes[key] = vectors
    return axes


def check(a):
    primary = g.review.load()
    rows = g.review.check(primary)
    require(a['status']=='sample_qc_pending_review' and a['runs']==g.RUNS and
            g.review.TABLE.read_text()==g.review.table(rows), 'Run identities or QC table changed')
    expected = dict(revision=REV, images=g.images(), primary_report_sha256=g.review.PIN,
                    map_sha256=primary['reports'][g.q.RUN]['recipe']['map_sha256'],
                    table_sha256=digest(g.review.TABLE), code_sha256=digest(g.ROOT/'scripts/gene_qc.R'),
                    nextflow='26.04.9')
    require(a['inputs']==expected, 'Changed input receipt')
    require(set(a['files'])==set(g.ARTIFACTS) and
            all(re.fullmatch('[0-9a-f]{64}',v) for v in a['files'].values()), 'Invalid inventory')
    for folder,pkg in [('qc','DESeq2_1.50.2'),('imported','tximport_1.38.2')]:
        require(pkg in a['logs'][folder+'/session.txt'] and 0<a['peak_bytes'][folder]<=8*g.q.GIB,
                'Package or memory check failed')
    for name,value in a['logs'].items():
        require(hashlib.sha256(value.encode()).hexdigest()==a['files'][name], 'Log changed')
    for key in ('imports','samples'):
        require([r['run'] for r in a[key]]==g.RUNS, 'Run order changed')
    for row,s,t in zip(rows,a['samples'],a['imports']):
        est = primary['reports'][row['run']]['estimates']['sum_NumReads']
        require(int(t['mapped'])==row['mapped'] and abs(float(t['estimated'])-est)<0.001
                and abs(est-row['mapped'])<1, 'Import totals changed')
        require(int(s['coding_retained'])==17845 and int(s['coding_zero'])==2286 and
                0<int(s['coding_ge10'])<=int(s['coding_positive'])<=17845 and
                0<int(s['coding_count'])<=row['mapped'] and 0<float(s['top100_coding_pct'])<=100 and
                0<float(s['library_factor'])<math.inf and
                0<float(s['norm_median'])<=float(s['norm_q90'])<math.inf, 'Invalid coding summary')
        row.update({k:float(v) for k,v in s.items() if k!='run'})
    for k in ('correlation','distance'):
        m = a['matrices'][k]
        require(len(m)==N and all(len(r)==N and all(map(math.isfinite,r)) for r in m),
                'Unexpected matrix shape or values')
        g.matrix([dict(run=run,**dict(zip(g.RUNS,r))) for run,r in zip(g.RUNS,m)],k)
    axes = check_axes(a,a['matrices']['distance'])
    for i,r in enumerate(rows):
        r['group'] = (r['drug'],r['hours'])
        for key,vs in axes.items():
            r[key] = [v[i] for v in vs]
    return rows


def local(folder, a):
    require(folder.resolve()==folder and folder.parent==g.OUT and
            digest(folder/'review.json')==PIN, 'Wrong WSL run')
    for name,h in a['files'].items():
        f = folder/name
        require(f.resolve()==f and digest(f)==h, 'Changed local result: '+name)
    require(json.loads((folder/'inputs.json').read_text())==a['inputs'], 'Changed local receipt')
    require(digest(g.q.MAP)==a['inputs']['map_sha256'], 'Changed gene map')
    primary = g.review.load()['reports']
    for run in g.RUNS:
        f = g.review.batch.BASE/run/'out/quant.sf'
        require(f.resolve()==f and digest(f)==primary[run]['files']['quant.sf'], 'Changed '+run)
    print('PASS: all 16 Salmon estimates, gene map, receipt and 20 local artifacts match')


def summarize(rows, a):
    for k in ('correlation','distance'):
        m = a['matrices'][k]
        for same in (True,False):
            pairs = [m[i][j] for i in range(N) for j in range(i)
                     if (rows[i]['group']==rows[j]['group'])==same]
            print(k, 'within' if same else 'between', len(pairs),
                  [round(x,5) for x in (min(pairs),median(pairs),max(pairs))])
    for j in range(3):
        x,y = ([r[k][j] for r in rows] for k in ('pca500','pca_all'))
        lanes = [r['lane'] for r in rows]
        print(f'PC{j+1}: |r| between selections {abs(correlation(x,y)):.4f}, '
              f'with lane {abs(correlation(x,lanes)):.4f} / {abs(correlation(y,lanes)):.4f}')
    for group in sorted({r['group'] for r in rows}):
        rr = [r for r in rows if r['group']==group]
        print(group, {k:(round(min(r[k] for r in rr),3),round(max(r[k] for r in rr),3))
                      for k in ['coding_positive','top100_coding_pct','norm_median','norm_q90']})
    print('PASS: 16 samples, 17,845 retained coding genes and both PCA summaries. No gene tests.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local', type=Path, help='Absolute path to the original WSL run directory')
    args = parser.parse_args()
    report = load()
    cohort = check(report)
    if args.local:
        local(args.local,report)
    summarize(cohort,report)
