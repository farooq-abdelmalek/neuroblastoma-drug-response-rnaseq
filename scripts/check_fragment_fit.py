"""Audit the two fragment-length refits and compare each to the frozen Phase 9 calls."""
import argparse
import json
import math
from pathlib import Path
from statistics import median
import zipfile

import check_omission as o
import review_fragments as f
from check_omission import ROOT, RUNS, KEYS, d, review, require

BASE = ROOT.parent/'results/GSE104526/fragment_fit'
SOURCES = ['scripts/'+k for k in ('fragment_fit.R','fragment_fit.sh','differential.R','gene_qc.R',
           'review_fragments.py','check_fragment_fit.py','check_omission.py','check_de.py','review_de.py')]
SOURCES += ['fragment_fit.nf','metadata/quantification/primary_qc.tsv']


def prepare(qc,baseline,out):
    d.prepare(qc,out)
    review.local(baseline)
    review.audit()
    stats = f.audit(local=True)
    inputs = json.loads((out/'inputs.json').read_text())
    tx = d.qc.load()['inputs']['images']['tximport']['image']
    inputs['images'] = dict(tximport=tx,deseq2=inputs['images']['deseq2'])
    (out/'tximport.image').write_text(tx+'\n')
    inputs.update(phase9_audit=review.AUDIT,phase9_zip=review.PIN,phase9_run=baseline.name,
                  fragment_reports=f.PINS,fragment_summary=stats,primary_quant=f.primary.PIN,
                  files={k:d.qc.digest(ROOT/k) for k in SOURCES},
                  filter_sha256=d.qc.digest(qc/'qc/gene_filter.tsv'),map_sha256=d.qc.digest(f.q.MAP))
    (out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
    print('PASS: all alternate quantifications, primary model and frozen gene list')


def check_import(folder,mean):
    rows = d.qc.g.read_table(folder/'imported/import.tsv')
    reports = f.load(mean)['reports']
    require(int((folder/'imported/mean.txt').read_text())==mean,'Wrong import')
    for row in rows:
        r = reports[row['run']]
        require(int(row['mapped'])==r['mapping']['mapped'] and
                abs(float(row['estimated'])-r['estimates']['sum_NumReads'])<.001,
                'Gene and transcript counts differ')
    tasks = d.read(folder/'trace.tsv')
    require(len(tasks)==2 and {t['name'] for t in tasks}=={'FRAGMENT_IMPORT','FRAGMENT_WALD'}
            and all(t['status'] in ('COMPLETED','CACHED') and t['exit']=='0' for t in tasks),
            'Incomplete execution')
    for kind in ('imported','fit'):
        require(0<int((folder/kind/'peak.txt').read_text())<=8*2**30,'Unexpected peak memory')


def validate_rows(folder,records,mean):
    s, = d.read(folder/'summary.tsv')
    require(int(s['mean_bp'])==mean and int(s['n'])==16 and int(s['rank'])==5
            and int(s['residual_df'])==11 and s['trend'] in ('parametric','local'),'Invalid design')
    scales = d.read(folder/'normalization.tsv')
    require([r['run'] for r in scales]==RUNS and all(0<float(r['scale'])<math.inf for r in scales)
            and abs(sum(math.log(float(r['scale'])) for r in scales))<1e-5,'Normalization mismatch')
    excluded = d.read(folder/'outside.tsv')
    ids = {r['gene_id'] for r in records}
    require(len(excluded)==int(s['outside'])==len({r['gene_id'] for r in excluded})
            and all(r['gene_id'] not in ids and int(r['total'])>0 for r in excluded),'Outside gene mismatch')
    cutoff = float(s['filter_threshold'])
    require(0<=cutoff<math.inf,'Wrong filter threshold')
    tables = {k:d.read(folder/(k+'.tsv')) for k in KEYS}
    zeros,counts = (d.read(folder/(k+'.tsv')) for k in ('zeros','counts'))
    valid = [[],[],[]]
    primary = []
    failed = empty = 0
    for original,a,b,c,x,y in zip(records,*tables.values(),zeros,counts,strict=True):
        require(all(r['gene_id']==original['gene_id'] for r in (a,b,c,x,y)) and
                list(y)==['gene_id',*RUNS],'Gene or library order mismatch')
        values = [int(y[k]) for k in RUNS]
        zero = o.empty_groups(values,None)
        mu = float(x['baseMean'])
        require(min(values)>=0 and [x[k] for k in o.ZEROS]==[str(z).upper() for z in zero]
                and 0<=mu<math.inf and (mu==0)==all(zero),'Inconsistent count data')
        if a['status'] in ('all_zero','nonconverged'):
            require((a['status']=='all_zero')==all(zero)
                    and all(t['status']==a['status'] and all(t[k]=='NA' for k in t
                        if k not in ('status','gene_id')) for t in (a,b,c)),'Invalid unavailable row')
            failed += int(not all(zero))
            empty += int(all(zero))
            continue
        require(not all(zero),'Estimate for an all-zero row')
        early,late = not all(zero[:2]),not all(zero[2:])
        effects = []
        for j,(r,ok) in enumerate(zip((a,b,c),(early and late,early,late))):
            require(r['informative']==str(ok).upper(),'Wrong informative flag')
            effects.append(d.wald(r))
            valid[j].append(r)
        require(abs(effects[2]-effects[1]-effects[0])<1e-5,'Interaction identity failed')
        tested = a['status']=='tested'
        require(tested==(mu>=cutoff) or d.same(mu,cutoff),'Independent filter mismatch')
        primary.append(float(a['p']) if tested else None)
    tests = sum(p is not None for p in primary)
    d.check_adj(valid[0],d.bh(primary,tests))
    secondary = valid[1]+valid[2]
    d.check_adj(secondary,d.bh([float(r['p']) for r in secondary],2*len(records)))
    require(tests==int(s['adjusted']) and empty==int(s['all_zero'])
            and failed==int(s['failed']) and failed<=int(s['retried'])
            and sum(r['discovery']=='TRUE' for r in valid[0])==int(s['discoveries']),'Refit totals differ')
    return tables,s


def effect(row):
    return float(row['log2FC']) if row['informative']=='TRUE' else None


def compare(original,alt):
    require(all(x['gene_id']==y['gene_id'] for x,y in zip(original,alt,strict=True)),'Gene mismatch')
    a,b = [list(map(effect,rows)) for rows in (original,alt)]
    calls = [{i for i,r in enumerate(rows) if r['discovery']=='TRUE'} for rows in (original,alt)]
    main,new = calls
    lost = main-new
    shared = [i for i,(x,y) in enumerate(zip(a,b)) if x is not None and y is not None]
    shifts = {i:abs(a[i]-b[i]) for i in shared}
    worst = max(shifts,key=shifts.get)
    rev = [i for i in shared if a[i]*b[i]<0]
    return dict(**o.shared_stats(a,b),primary=len(main),alternate=len(new),retained=len(main & new),
                gains=len(new-main),losses=len(lost),lost_filtered=sum(alt[i]['status']=='filtered' for i in lost),
                lost_untested=sum(alt[i]['status'] in ('all_zero','nonconverged') for i in lost),
                original_unavailable=a.count(None),alternative_unavailable=b.count(None),
                primary_calls_unavailable=len(main-set(shared)),primary_calls_reversed=len(main.intersection(rev)),
                primary_calls_same_sign=sum(i in main and a[i]*b[i]>0 for i in shared),
                median_abs_shift=median(shifts.values()),largest_shift_gene=original[worst]['gene_id'])


def paired_rows(records,tables,key):
    for i,r in enumerate(records):
        row = dict(gene_id=r['gene_id'],symbol=r['symbol'])
        base = r[KEYS[key]]
        for m,t in [(150,base)]+[(m,tables[m][key][i]) for m in f.PINS]:
            row.update({name+'_'+str(m):t[name] for name in ('log2FC','informative','status','padj','discovery')})
            if m!=150:
                x,y = effect(base),effect(t)
                ok = x is not None and y is not None
                row['shift_'+str(m)] = y-x if ok else 'NA'
                row['reversal_'+str(m)] = str(x*y<0).upper() if ok else 'NA'
        yield row


def finish(out):
    records = review.audit()
    inputs = json.loads((out/'inputs.json').read_text())
    require(inputs['phase9_audit']==review.AUDIT and inputs['phase9_zip']==review.PIN
            and inputs['fragment_reports']=={str(k):v for k,v in f.PINS.items()}
            and inputs['files']=={k:d.qc.digest(ROOT/k) for k in SOURCES},'Changed provenance')
    files = ['inputs.json','docker.version','nextflow.version']
    models,results = {},{}
    for m in f.PINS:
        folder = out/str(m)
        check_import(folder,m)
        tables,summary = validate_rows(folder/'fit',records,m)
        models[m] = tables
        stats = {k:compare([r[v] for r in records],tables[k]) for k,v in KEYS.items()}
        results[str(m)] = dict(fit=summary,comparisons=stats)
        print(m,'interaction',stats['interaction'],flush=True)
        names = ['trace.tsv','nextflow.log']+['imported/'+k for k in
                 ('import.tsv','import.log','peak.txt','session.txt','mean.txt')]
        names += ['fit/'+k for k in o.FILES+['peak.txt','analysis.log','counts.tsv','outside.tsv']]
        files.extend(str(m)+'/'+k for k in names)
    for k in KEYS:
        file = k+'_comparison.tsv'
        o.write_table(out/file,paired_rows(records,models,k))
        files.append(file)
    receipt = dict(inputs=inputs,refits=results,sha256={k:d.qc.digest(out/k) for k in files},
                   imports={str(m):d.qc.digest(out/str(m)/'imported/genes.rds') for m in f.PINS})
    (out/'summary.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    with zipfile.ZipFile(out/'review.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
        for name in files+['summary.json']:
            z.write(out/name,name)
    print('PASS: 140 and 190 bp refits reconciled across 17,845 genes. Phase 9 list unchanged.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['prepare','finish'])
    parser.add_argument('out',type=Path)
    parser.add_argument('--qc',type=Path)
    parser.add_argument('--baseline',type=Path)
    args = parser.parse_args()
    require(args.out.parent==BASE and args.out.resolve()==args.out and args.out.is_dir(),'Wrong results path')
    if args.stage=='prepare':
        prepare(args.qc,args.baseline,args.out)
    else:
        finish(args.out)
