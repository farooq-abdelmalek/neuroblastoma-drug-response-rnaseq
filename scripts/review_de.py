"""Read-only Phase 9 evidence audit and reproducible export of labeled gene tables."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import lzma
import math
from pathlib import Path
import re
from statistics import median
import tempfile
import zipfile

import check_de as d
from prepare_reference import require

ROOT = d.ROOT
DIR = ROOT/'metadata/de'
PIN = '40784fd91db6ba2e89b88bcf1983e1d2019bcf629df8c3228892c1ff3f406382'
AUDIT = '1ca5fef0c7f862f6a027f0532e68fee0106619ca8e203b7eaf6fda92f47fedf3'
REV = '3bd0d2e5fda2db74c8df505c6814e7bcdb4b0dfc'
TABLES = {'interaction':'fit/interaction.tsv','h4':'fit/h4.tsv','h24':'fit/h24.tsv',
          'diagnostics':'fit/diagnostics.tsv','apeglm':'display/interaction.tsv'}
NORM = 'fit/normalized.tsv'
GROUPS = ('DMSO_4','HCI2509_4','DMSO_24','HCI2509_24')
SMALL = sorted(set(d.PUBLIC)-set(TABLES.values())-{NORM} | {'audit.json'})
SYMBOLS = DIR/'symbols.tsv'
sha = lambda b: hashlib.sha256(b).hexdigest()


def design():
    return d.read(ROOT/'metadata/quantification/primary_qc.tsv')


def groups():
    return {k:[r['run'] for r in design() if r['drug']+'_'+r['hours']==k] for k in GROUPS}


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode()),delimiter='\t'))


def labels(gtf,ids):
    name = 'gencode.v50.primary_assembly.annotation.gtf.gz'
    source = json.loads((ROOT/'metadata/reference/primary_report.json').read_text())['inputs'][name]
    require(d.qc.digest(gtf)==source['sha256'],'Wrong GENCODE release')
    names = {}
    with gzip.open(gtf,'rt',encoding='utf8') as stream:
        for line in stream:
            if '\tgene\t' not in line:
                continue
            fields = dict(re.findall(r'(\w+) "([^"]+)"',line.split('\t')[8]))
            if fields['gene_type']=='protein_coding':
                key = fields['gene_id']
                require(key not in names,'Repeated gene ID')
                names[key] = fields['gene_name']
    require(len(names)==20131 and set(ids)<=names.keys(),'Unmapped coding ID')
    return ('gene_id\tsymbol\n'+''.join(k+'\t'+names[k]+'\n' for k in ids)).encode()


def archive(path,gtf):
    require(d.qc.digest(path)==PIN,'Unexpected bundle')
    with zipfile.ZipFile(path) as z:
        require(sorted(z.namelist())==sorted(d.PUBLIC+['audit.json']),'Unexpected contents')
        content = {k:z.read(k) for k in z.namelist()}
    manifest = verify_bytes(content)
    ids = [r['gene_id'] for r in rows(content[TABLES['interaction']])]
    def put(file,data):
        if file.exists():
            old = file.read_bytes()
            if file.suffix=='.xz':
                old,data = lzma.decompress(old),lzma.decompress(data)
            require(old==data,'Existing file differs: '+str(file))
        else:
            file.write_bytes(data)
    symbols = labels(gtf,ids)
    put(SYMBOLS,symbols)
    print('Symbol SHA-256',sha(symbols),flush=True)
    for k,file in TABLES.items():
        put(DIR/(k+'.tsv.xz'),lzma.compress(content[file]))
    counts = rows(content[NORM])
    for key,runs in groups().items():
        fields = ['gene_id',*runs]
        table = '\t'.join(fields)+'\n'+''.join('\t'.join(r[f] for f in fields)+'\n' for r in counts)
        put(DIR/('normalized_'+key+'.tsv.xz'),lzma.compress(table.encode()))
    put(DIR/'receipt.json',(json.dumps({k:content[k].decode() for k in SMALL},indent=2)+'\n').encode())
    print('Archived',manifest['summary']['genes'],'genes')


def verify_bytes(content):
    require(sha(content['audit.json'])==AUDIT,'Changed audit receipt')
    manifest = json.loads(content['audit.json'])
    for k in d.PUBLIC:
        require(sha(content[k])==manifest['files'][k],'Changed result: '+k)
    return manifest


def restore():
    content = {k:v.encode() for k,v in json.loads((DIR/'receipt.json').read_text()).items()}
    for key,name in TABLES.items():
        content[name] = lzma.decompress((DIR/(key+'.tsv.xz')).read_bytes())
    columns = ['gene_id',*d.qc.g.RUNS]
    pieces = []
    for key,runs in groups().items():
        records = rows(lzma.decompress((DIR/('normalized_'+key+'.tsv.xz')).read_bytes()))
        require(len(records)==17845 and list(records[0])==['gene_id',*runs],'Count group changed')
        pieces.append(records)
    lines = ['\t'.join(columns)]
    for parts in zip(*pieces):
        require(len({r['gene_id'] for r in parts})==1,'Mismatched normalized rows')
        entry = {k:v for r in parts for k,v in r.items()}
        lines.append('\t'.join(entry[c] for c in columns))
    content[NORM] = ('\n'.join(lines)+'\n').encode()
    verify_bytes(content)
    return content


def check_counts(normalized,diag):
    require(list(normalized)==['gene_id',*d.qc.g.RUNS] and normalized['gene_id']==diag['gene_id'],
            'Wrong count order')
    values = [float(normalized[k]) for k in d.qc.g.RUNS]
    require(all(math.isfinite(x) and x>=0 for x in values) and
            d.same(sum(values)/16,float(diag['baseMean'])),'Inconsistent normalized mean')
    for key in ('disp_gene','disp_fit','disp_final'):
        require(0<float(diag[key])<math.inf,'Invalid dispersion')
    return values


def check_design(content):
    design_rows = rows(content['fit/design.tsv'])
    require(len(design_rows)==16 and [r['run'] for r in design_rows]==d.qc.g.RUNS,'Design changed')
    for row,s in zip(design_rows,design()):
        t,u = int(s['hours']=='24'),int(s['drug']=='HCI2509')
        require(list(row.values())==[s['run'],'1',str(int(s['lane'])-1),str(t),str(u),str(t*u)],
                'Unexpected model matrix')
    coefs = rows(content['fit/contrasts.tsv'])
    require([r['coefficient'] for r in coefs]==['Intercept','lane_2_vs_1','time_24_vs_4',
            'drug_HCI2509_vs_DMSO','time24.drugHCI2509'],'Coefficient order changed')
    for k,expected in [('interaction','00001'),('h4','00010'),('h24','00011')]:
        require(''.join(r[k] for r in coefs)==expected,'Wrong contrast: '+k)


def audit():
    content = restore()
    manifest = verify_bytes(content)
    inputs = json.loads(content['inputs.json'])
    qc = d.qc.load()
    d.qc.check(qc)
    require(inputs['revision']==REV and inputs['freeze_revision']==d.FREEZE
            and inputs['reactome']==d.reactome.audit() and inputs['qc_sha256']==d.qc.PIN
            and inputs['model_input_sha256']==qc['files']['qc/coding_normalized.rds']
            and inputs['code_sha256']==d.qc.digest(ROOT/'scripts/differential.R')
            and inputs['images']=={'deseq2':qc['inputs']['images']['deseq2']['image'],
                'apeglm':(DIR/'apeglm.image').read_text().strip()},'Input provenance differs')
    check_design(content)
    require(d.qc.digest(SYMBOLS)==SYMBOL_PIN,'Changed gene labels')
    symbols = d.read(SYMBOLS)
    ids = [r['gene_id'] for r in symbols]
    require(len(ids)==17845,'Gene universe changed')
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for k in list(TABLES.values())+['fit/summary.tsv']:
            target = folder/k
            target.parent.mkdir(exist_ok=True)
            target.write_bytes(content[k])
        require(d.check(folder,ids)==manifest['summary'],'Wald summary differs')
    tables = [rows(content[k]) for k in TABLES.values()]
    norm = rows(content[NORM])
    blocks = groups()
    out = []
    for sym,a,b,c,x,h,n in zip(symbols,*tables,norm,strict=True):
        v = check_counts(n,x)
        for group,runs in blocks.items():
            drug,time = group.split('_')
            col = 'zero_'+time+('_vehicle' if drug=='DMSO' else '_drug')
            require(all(float(n[r])==0 for r in runs)==(x[col]=='TRUE'),'Wrong empty group')
        out.append(dict(**sym,a=a,b=b,c=c,x=x,h=h,v=v))
    for j,s in enumerate(qc['samples']):
        col = sorted(r['v'][j] for r in out)
        # R quantile type 7, p = 0.9.
        q = col[16059]*.4+col[16060]*.6
        require(d.same(median(col),float(s['norm_median'])) and d.same(q,float(s['norm_q90']))
                and sum(y>0 for y in col)==int(s['coding_positive']),'Phase 8 count profile changed')
    return out


def hit(row,key='a'):
    return row[key]['discovery']=='TRUE'


def order(row):
    return (not hit(row),-abs(float(row['h']['apeglm_log2FC'])),row['gene_id'])


def flat(records):
    for r in sorted(records,key=order):
        out = dict(symbol=r['symbol'],**r['x'])
        for key,prefix in [('a','interaction'),('b','h4'),('c','h24'),('h','display')]:
            out.update({prefix+'_'+k:v for k,v in r[key].items() if k!='gene_id'})
        yield out


def export(records,dest):
    buf = io.StringIO()
    it = flat(records)
    first = next(it)
    w = csv.DictWriter(buf,fieldnames=list(first),delimiter='\t',lineterminator='\n')
    w.writeheader()
    w.writerow(first)
    w.writerows(it)
    data = buf.getvalue().encode()
    if dest.exists():
        require(dest.read_bytes()==data,'Refusing to overwrite changed export')
    else:
        dest.write_bytes(data)
    print('Labeled table:',dest)


def local(folder):
    require(folder.resolve()==folder and folder.parent==d.BASE and
            d.qc.digest(folder/'review.zip')==PIN,'Unexpected study run')
    receipt = (folder/'audit.json').read_bytes()
    require(sha(receipt)==AUDIT,'Changed local audit')
    for k,h in json.loads(receipt)['files'].items():
        require((folder/k).resolve()==folder/k and d.qc.digest(folder/k)==h,'Changed local file: '+k)
    print('PASS: original review archive, fitted model and local artifacts')


def summary(records):
    for k,label in [('a','Interaction'),('b','4 h'),('c','24 h')]:
        hits = [r for r in records if hit(r,k)]
        positive = sum(float(r[k]['log2FC'])>0 for r in hits)
        print(label,'discoveries, positive, negative:',len(hits),positive,len(hits)-positive)
    for early,late in [(True,True),(True,False),(False,True),(False,False)]:
        group = [r for r in records if hit(r,'b')==early and hit(r,'c')==late]
        print('4 h and 24 h calls:',early,late,'total',len(group),'interaction',
              sum(map(hit,group)),'filtered',sum(r['a']['status']=='filtered' for r in group))
    print('Flagged discoveries:',[r['symbol'] for r in records if hit(r) and r['x']['cook_flag']=='TRUE'])
    print('PASS: reran the Wald and BH checks on all 17,845 genes and reconciled all 16 sample profiles')


SYMBOL_PIN = '711df17a401ddbde50e5a19e2d76f11de7a9434c6ff9c254a069bd6832216a98'
if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',type=Path)
    parser.add_argument('--export',type=Path)
    parser.add_argument('--rebuild',nargs=2,type=Path,metavar=('ZIP','GTF_GZ'))
    args = parser.parse_args()
    if args.rebuild:
        archive(*args.rebuild)
    else:
        data = audit()
        summary(data)
        if args.local:
            local(args.local)
        if args.export:
            export(data,args.export)
