"""Recheck the three Wald tables and multiplicity independently of R."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

import freeze_reactome as reactome
import review_gene_qc as qc
from prepare_reference import require

ROOT = qc.g.ROOT
BASE = ROOT.parent/'results/GSE104526/differential'
FREEZE = 'cdedd4f524dbc5905dc8d3092c3f28fc4840c97a'
TABLES = ['fit/'+name+'.tsv' for name in ('interaction','h4','h24','diagnostics',
          'normalized','influence','design','contrasts','summary','filter_curve')]
PUBLIC = TABLES+['display/interaction.tsv','display/prior.txt','inputs.json','trace.tsv',
                 'fixture-fit.log','fixture-ape.log','docker.version','nextflow.version',
                 'fit/analysis.log','fit/session.txt','fit/peak.txt',
                 'display/analysis.log','display/session.txt','display/peak.txt']


def prepare(source,out):
    host = Path('/mnt/c')
    require(host.is_mount() and min(shutil.disk_usage(d).free for d in (host,out))>=38*2**30,
            'Need 38 GiB available including the 30 GiB reserve')
    subprocess.run(['git','merge-base','--is-ancestor',FREEZE,'HEAD'],cwd=ROOT,check=True)
    release = reactome.audit()
    require(release['tsv_sha256']=='1b7d08b2432ee603880a1a88d7e615182264d5c5fa3a7b8d67fe969f4830d01c',
            'Reactome freeze differs')
    print('PASS: Reactome 98 all-level mapping frozen before testing')
    report = qc.load()
    qc.check(report)
    qc.local(source,report)
    pins = dict(deseq2=report['inputs']['images']['deseq2']['image'],
                apeglm=(ROOT/'metadata/de/apeglm.image').read_text().strip())
    for name,pin in pins.items():
        require(re.fullmatch(r'quay\.io/biocontainers/bioconductor-'+name+'@sha256:[0-9a-f]{64}',pin),
                'Unexpected container')
        (out/(name+'.image')).write_text(pin+'\n')
    rev = subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
    inputs = dict(revision=rev,freeze_revision=FREEZE,reactome=release,qc_sha256=qc.PIN,
                  source=source.name,images=pins,nextflow='26.04.9',seed=104526,
                  code_sha256=qc.digest(ROOT/'scripts/differential.R'),
                  model_input_sha256=report['files']['qc/coding_normalized.rds'])
    (out/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')


def read(path):
    with path.open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def bh(values,n):
    valid = sorted((p,i) for i,p in enumerate(values) if p is not None)
    require(n>=len(valid) and all(0<=p<=1 for p,i in valid),'Invalid BH inputs')
    result = [None]*len(values)
    q = 1.
    for j in range(len(valid),0,-1):
        p,i = valid[j-1]
        q = min(q,p*n/j)
        result[i] = q
    return result


def same(x,y):
    return math.isclose(x,y,rel_tol=1e-8,abs_tol=1e-10)


def wald(r):
    b,se,lo,hi,z,p = (float(r[k]) for k in ('log2FC','se','lo95','hi95','stat','p'))
    require(all(map(math.isfinite,(b,se,lo,hi,z,p))) and se>0 and 0<=p<=1 and
            same(b/se,z) and same(lo,b-1.959963984540054*se) and same(hi,b+1.959963984540054*se)
            and math.isclose(math.erfc(abs(z)/math.sqrt(2)),p,rel_tol=1e-6,abs_tol=1e-300),
            'Wald check failed for '+r['gene_id'])
    return b


def check_adj(rows,expected):
    require(len(rows)==len(expected),'Wrong adjustment family size')
    for r,q in zip(rows,expected):
        if q is None:
            require(r['status']=='filtered' and r['padj']==r['discovery']=='NA',
                    'Filtered test must stay missing')
        else:
            require(r['status']=='tested' and math.isclose(float(r['padj']),q,rel_tol=1e-8,abs_tol=1e-300)
                    and r['discovery']==str(float(r['padj'])<=.05).upper(),'Adjusted result mismatch')


def check(folder,ids):
    n = len(ids)
    require(n==len(set(ids)) and n>0,'Missing or duplicated genes')
    def genes(file):
        rows = read(folder/file)
        require([r['gene_id'] for r in rows]==ids,'Gene order mismatch in '+file)
        return rows
    a,b,c,d,shrink = [genes(f) for f in TABLES[:4]+['display/interaction.tsv']]
    summary, = read(folder/'fit/summary.tsv')
    require(int(summary['genes'])==n and int(summary['secondary_family'])==2*n and
            summary['trend'] in ('parametric','local'),'Invalid fit summary')
    cutoff = float(summary['cook_cutoff'])
    threshold = float(summary['filter_threshold'])
    require(0<=threshold<math.inf and same(cutoff,5.316008918608493),'Invalid cutoffs')
    p1 = []
    for i,early,late,diag in zip(a,b,c,d):
        require(abs(wald(i)+wald(early)-wald(late))<1e-5,'Interaction sign or sum mismatch')
        require(diag['converged']=='TRUE' and 0<float(diag['disp_final'])<math.inf
                and diag['cook_flag']==str(float(diag['max_cook'])>cutoff).upper(),
                'Convergence or influence error')
        valid = [not (diag['zero_'+h+'_vehicle']==diag['zero_'+h+'_drug']=='TRUE')
                 for h in ('4','24')]
        require([r['informative'] for r in (i,early,late)]==
                [str(v).upper() for v in [all(valid),*valid]],'All-zero group flag changed')
        keep = i['status']=='tested'
        mean = float(diag['baseMean'])
        require(0<mean<math.inf and (keep==(mean>=threshold) or same(mean,threshold)),
                'Independent filter mismatch')
        p1.append(float(i['p']) if keep else None)
    tested = sum(p is not None for p in p1)
    check_adj(a,bh(p1,tested))
    check_adj(b+c,bh([float(r['p']) for r in b+c],2*n))
    for k,rows in [('primary',a),('h4',b),('h24',c)]:
        require(sum(r['discovery']=='TRUE' for r in rows)==int(summary[k+'_discoveries']),
                'Incorrect discovery total')
    require(tested==int(summary['primary_tested'])==n-int(summary['primary_filtered'])
            and sum(r['cook_flag']=='TRUE' for r in d)==int(summary['cook_flags'])
            and sum(r['informative']=='FALSE' for r in a)==int(summary['zero_time']),
            'Summary count mismatch')
    usable = [r for r in shrink if r['usable']=='TRUE']
    require(usable and all(float(r['convergence'])==0 and math.isfinite(float(r['apeglm_log2FC']))
            and 0<float(r['posterior_sd'])<math.inf for r in usable),'Invalid display estimates')
    summary['unusable_display'] = n-len(usable)
    summary['uninterpretable_primary_hits'] = sum(r['informative']=='FALSE' and r['discovery']=='TRUE' for r in a)
    return summary


def finish(source,out):
    ids = [r['gene_id'] for r in read(source/'qc/gene_filter.tsv') if r['decision']=='retained']
    require(len(ids)==17845 and qc.digest(source/'qc/gene_filter.tsv')==
            qc.load()['files']['qc/gene_filter.tsv'],'Gene universe changed')
    summary = check(out,ids)
    for k in ('fit','display'):
        require(0<int((out/k/'peak.txt').read_text())<=8*2**30,'Unexpected memory peak')
    trace = read(out/'trace.tsv')
    require(len(trace)==2 and {r['name'] for r in trace}=={'FIT_WALD','SHRINK_INTERACTION'} and
            all(r['status'] in ('COMPLETED','CACHED') and r['exit']=='0' for r in trace),
            'Unexpected task trace')
    files = {name:qc.digest(out/name) for name in PUBLIC+['fit/model.rds','fit/ape_input.rds']}
    (out/'audit.json').write_text(json.dumps(dict(summary=summary,files=files),indent=2)+'\n')
    with zipfile.ZipFile(out/'review.zip','x',compression=zipfile.ZIP_DEFLATED) as z:
        for name in PUBLIC+['audit.json']:
            z.write(out/name,name)
    print(json.dumps(summary,indent=2))
    print('PASS: all 17,845 genes reconciled. Review required before interpretation.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['prepare','fixture','finish'])
    parser.add_argument('source',type=Path)
    parser.add_argument('out',type=Path)
    args = parser.parse_args()
    require(args.out.parent==BASE and args.out.resolve()==args.out and args.out.is_dir(),
            'Unexpected results directory')
    if args.stage=='fixture':
        check(args.source,['fixture'+str(i) for i in range(1,1201)])
        print('PASS: synthetic checks for intervals, contrasts, BH families and shrinkage')
    else:
        (prepare if args.stage=='prepare' else finish)(args.source,args.out)
