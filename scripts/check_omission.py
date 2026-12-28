"""Audit Phase 10A refits against the frozen Phase 9 estimates."""
import argparse
import csv
import json
import math
from pathlib import Path
from statistics import correlation
import subprocess
import zipfile

import review_de as review
from review_de import d, require

ROOT = review.ROOT
BASE = ROOT.parent/'results/GSE104526/omissions'
RUNS = d.qc.g.RUNS
KEYS = {'interaction':'a','h4':'b','h24':'c'}
GROUPS = [[RUNS.index(run) for run in group] for group in review.groups().values()]
ZEROS = ('zero_4_vehicle','zero_4_drug','zero_24_vehicle','zero_24_drug')
FILES = [name+'.tsv' for name in (*KEYS,'zeros','summary','normalization')]+['session.txt']


def prepare(qc,baseline,out):
    d.prepare(qc,out)
    review.local(baseline)
    review.audit()
    inputs = json.loads((out/'inputs.json').read_text())
    inputs.update(phase9_audit=review.AUDIT,phase9_zip=review.PIN,phase9_run=baseline.name,
                  omissions=RUNS,files={k:d.qc.digest(ROOT/k) for k in [
                      'scripts/check_omission.py','scripts/omission.R','scripts/gene_qc.R',
                      'scripts/omission.sh','omission.nf','metadata/quantification/primary_qc.tsv']})
    inputs['images'].pop('apeglm')
    inputs['fragment_plan'] = fragment_plan()
    (out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
    print('PASS: original Phase 8 dataset and Phase 9 results verified')


def fragment_plan():
    # Budget only. No raw read or index access during the omission study.
    reports = d.qc.g.review.load()['reports']
    require(set(reports)==set(RUNS),'Incomplete primary quantification evidence')
    seconds = 0.
    for run in RUNS:
        recipe = reports[run]['recipe']['args']
        step = reports[run]['steps']['quant']
        require(recipe[-5:]==['--fldMean','150','--fldSD','20','--validateMappings']
                and step['command']==['salmon',*recipe] and step['exit_code']==0,
                'Unexpected fragment-length baseline')
        seconds += step['seconds']
    return dict(baseline_bp=150,means_bp=[140,190],sd_bp=20,tasks=2*len(RUNS),
                primary_seconds=round(seconds,2),projected_mapper_hours=round(2*seconds/3600,2))


def empty_groups(values,omitted):
    return [all(values[j]==0 for j in block if j!=omitted) for block in GROUPS]


def check_fit(folder,records,run):
    omitted = RUNS.index(run) if run!='full' else None
    samples = [v for v in RUNS if v!=run]
    summary, = d.read(folder/'summary.tsv')
    require(summary['omitted']==run and int(summary['n'])==len(samples)
            and int(summary['rank'])==5 and int(summary['residual_df'])==len(samples)-5
            and summary['trend'] in ('parametric','local'),'Invalid subset design')
    scales = d.read(folder/'normalization.tsv')
    require([r['run'] for r in scales]==samples and
            all(0<float(r['scale'])<math.inf for r in scales) and
            abs(sum(math.log(float(r['scale'])) for r in scales))<1e-5,'Normalization mismatch')
    threshold = float(summary['filter_threshold'])
    require(0<=threshold<math.inf,'Invalid threshold')
    blocks = [d.read(folder/(k+'.tsv')) for k in (*KEYS,'zeros')]
    model = {k:[] for k in KEYS}
    nzero = failed = 0
    valid = [[],[],[]]
    primary = []
    for orig,a,b,c,x in zip(records,*blocks,strict=True):
        require(all(r['gene_id']==orig['gene_id'] for r in (a,b,c,x)),'Changed gene order')
        zero = empty_groups(orig['v'],omitted)
        require([x[k] for k in ZEROS]==[str(z).upper() for z in zero],'Wrong empty cells')
        mean = float(x['baseMean'])
        require(0<=mean<math.inf and (mean==0)==all(zero),'Unexpected subset mean')
        if a['status'] in ('nonconverged','all_zero'):
            require((a['status']=='all_zero')==all(zero) and
                    all(t['status']==a['status'] and all(t[k]=='NA' for k in t
                        if k not in ('status','gene_id')) for t in (a,b,c)),'Invalid unavailable row')
            nzero += int(all(zero))
            failed += int(not all(zero))
            for key in KEYS:
                model[key].append(None)
            continue
        require(not all(zero),'Zero row had an estimate')
        early,late = not all(zero[:2]),not all(zero[2:])
        effects = []
        for j,(k,r,ok) in enumerate(zip(KEYS,(a,b,c),(early and late,early,late))):
            require(r['informative']==str(ok).upper(),'Wrong informative flag')
            effects.append(d.wald(r))
            valid[j].append(r)
            model[k].append(effects[-1] if ok else None)
            if run=='full':
                original = orig[KEYS[k]]
                require(all(d.same(float(original[f]),float(r[f])) for f in ('log2FC','se','stat','p'))
                        and original['status']==r['status'] and original['discovery']==r['discovery']
                        and d.same(mean,float(orig['x']['baseMean'])),'Full model differs: '+orig['gene_id'])
        require(abs(effects[2]-effects[1]-effects[0])<1e-5,'Interaction sign or sum changed')
        keep = a['status']=='tested'
        require((keep==(mean>=threshold) or d.same(mean,threshold)),'Wrong independent filter')
        primary.append(float(a['p']) if keep else None)
    tested = sum(x is not None for x in primary)
    d.check_adj(valid[0],d.bh(primary,tested))
    secondary = valid[1]+valid[2]
    d.check_adj(secondary,d.bh([float(r['p']) for r in secondary],2*len(records)))
    require(nzero==int(summary['all_zero']) and failed==int(summary['failed'])
            and failed<=int(summary['retried']) and tested==int(summary['adjusted'])
            and sum(r['discovery']=='TRUE' for r in valid[0])==int(summary['discoveries']),
            'Summary mismatch')
    if run=='full':
        require(nzero==failed==0 and tested==14039 and int(summary['discoveries'])==6294,
                'Full fit failed to reproduce the primary calls')
    return model,summary


def ranks(values):
    order = sorted(range(len(values)),key=values.__getitem__)
    result = [0.]*len(order)
    i = 0
    while i<len(order):
        j = i+1
        while j<len(order) and values[order[i]]==values[order[j]]:
            j+=1
        for k in range(i,j):
            result[order[k]]=(i+1+j)/2
        i = j
    return result


def shared_stats(original,refit):
    pairs = [(x,y) for x,y in zip(original,refit,strict=True) if x is not None and y is not None]
    a,b = zip(*pairs)
    return dict(shared=len(a),spearman=correlation(ranks(a),ranks(b)),
                reversed=sum(x*y<0 for x,y in pairs),max_abs_shift=max(abs(x-y) for x,y in pairs))


def changes(original,estimates):
    shared = [(run,v) for run,v in estimates.items() if v is not None and original is not None]
    reversals = [run for run,v in shared if original*v<0]
    missing = [run for run,v in estimates.items() if v is None]
    worst,shift = max(((run,abs(v-original)) for run,v in shared),key=lambda p:p[1],
                      default=('NA','NA'))
    return dict(shared=len(shared),unavailable=len(missing),missing_runs=','.join(missing),
                minimum=min((v for _,v in shared),default='NA'),
                maximum=max((v for _,v in shared),default='NA'),
                max_abs_shift=shift,largest_shift_run=worst,
                reversals=len(reversals) if shared else 'NA',reversal_runs=','.join(reversals))


def write_table(path,rows):
    rows = iter(rows)
    first = next(rows)
    with path.open('w',encoding='utf8',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=list(first),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)


def summarize(records,models,folder):
    original = {k:[float(r[f]['log2FC']) if r[f]['informative']=='TRUE' else None
                   for r in records] for k,f in KEYS.items()}
    active = [i for i,r in enumerate(records) if review.hit(r)]
    report = {}
    for key in KEYS:
        effects = original[key]
        rows = []
        for i,r in enumerate(records):
            estimates = {run:models[run][key][i] for run in RUNS}
            rows.append(dict(gene_id=r['gene_id'],symbol=r['symbol'],
                             phase9_interaction=r['a']['discovery'],
                             baseline=effects[i] if effects[i] is not None else 'NA',
                             **changes(effects[i],estimates)))
        write_table(folder/(key+'_stability.tsv'),rows)
        stats = {run:shared_stats(effects,models[run][key]) for run in RUNS}
        report[key] = dict(by_omission=stats)
        print(key,'minimum shared-effect Spearman',round(min(v['spearman'] for v in stats.values()),5))
        if key=='interaction':
            selected = [rows[i] for i in active]
            report[key].update(primary=len(active),
                complete=sum(r['shared']==16 for r in selected),
                complete_no_reversal=sum(r['shared']==16 and r['reversals']==0 for r in selected),
                any_observed_reversal=sum(bool(r['reversal_runs']) for r in selected),
                incomplete=sum(r['shared']<16 for r in selected))
            print('Interaction stability among original discoveries:',
                  {k:v for k,v in report[key].items() if k!='by_omission'})
            flagged = [i for i in active if records[i]['x']['cook_flag']=='TRUE']
            i, = flagged
            require(records[i]['symbol']=='KLF5','Changed influence flag')
            report['KLF5'] = dict(summary=rows[i],estimates={run:models[run][key][i] for run in RUNS})
            print('KLF5 interaction, original and omitting SRR6127400:',effects[i],
                  models['SRR6127400'][key][i])
    return report


def finish(out):
    records = review.audit()
    check_fit(out/'full',records,'full')
    tasks = d.read(out/'trace.tsv')
    require(len(tasks)==16 and {t['name'] for t in tasks}=={'OMIT ('+run+')' for run in RUNS}
            and all(t['status'] in ('COMPLETED','CACHED') and t['exit']=='0' for t in tasks),
            'Incomplete Nextflow execution')
    models,details = {},{}
    for run in RUNS:
        folder = out/run
        peak = int((folder/'peak.txt').read_text())
        require(0<peak<=8*2**30,'Unexpected container memory')
        models[run],details[run] = check_fit(folder,records,run)
        details[run]['peak_bytes'] = peak
        print('Verified',run,flush=True)
    stats = summarize(records,models,out)
    files = ['inputs.json','trace.tsv','docker.version','nextflow.version','fixture.log','full.log']
    files += [f'full/{v}' for v in FILES]+[k+'_stability.tsv' for k in KEYS]
    files += [run+'/'+name for run in RUNS for name in FILES+['peak.txt','analysis.log']]
    receipt = dict(inputs=json.loads((out/'inputs.json').read_text()),refits=details,
                   statistics=stats,sha256={name:d.qc.digest(out/name) for name in files})
    (out/'summary.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    with zipfile.ZipFile(out/'review.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=3) as z:
        for name in files+['summary.json']:
            z.write(out/name,name)
    print('PASS: 16 omission fits reconciled. Original Phase 9 list unchanged.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['prepare','full','finish'])
    parser.add_argument('out',type=Path)
    parser.add_argument('--qc',type=Path)
    parser.add_argument('--baseline',type=Path)
    args = parser.parse_args()
    require(args.out.parent==BASE and args.out.resolve()==args.out and args.out.is_dir(),'Wrong results path')
    if args.stage=='prepare':
        prepare(args.qc,args.baseline,args.out)
    elif args.stage=='full':
        check_fit(args.out/'full',review.audit(),'full')
        print('PASS: all three Phase 9 contrasts reproduced. Starting 16 sequential refits.')
    else:
        finish(args.out)
