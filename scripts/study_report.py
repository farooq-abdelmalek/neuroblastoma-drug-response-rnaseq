"""Rebuild the standalone Quarto report from reviewed, tracked evidence."""
import argparse
import base64
from collections import Counter
import contextlib
import io
import json
import lzma
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import review_de as de
import review_enrichment as pathways
import review_fragment_fit as fragments
from prepare_reference import require

ROOT = de.ROOT
SRC = ROOT/'report'
META = ROOT/'metadata'
VERSION = '1.10.18'
NAME = 'GSE104526-report'
IMAGES = ('interaction-effects','sample-pca','omission-stability','pathway-curves','pathway-shared')
PINS = {
    'omission/summary.json':'a34c52a8f1a0cf7d7f08cb0bcf4af7744428efb1f2f975f5e05d190379f9f091',
    'omission/retention.json':'bab56a1e5ba5b3da390e894fd445d6c5026d140b7880dd6c9b1a31a591478b9b',
    'quantification/primary_qc.tsv':'da5351bb50826be22aa8136498ba2a3db22ad86d10591d366e07bcb0abfcdefc',
    'pathways/audit.json':'99838f19302b87bb8acbc87812c18d3bcf75fac940bac4dca62c2c2f5e3b2c50'
}


def accounting(records):
    counts = Counter(tuple(de.hit(r,k) for k in 'abc') for r in records)
    n = sum(v for (i,b,c),v in counts.items() if i)
    late_only = counts[True,False,True]+counts[False,False,True]
    return dict(n=len(records),hits=n,late_only=late_only,no_change_call=counts[False,False,True],
                neither=counts[True,False,False],filtered=sum(r['a']['status']=='filtered' for r in records),
                higher=sum(de.hit(r) and float(r['a']['log2FC'])>0 for r in records),
                lower=sum(de.hit(r) and float(r['a']['log2FC'])<0 for r in records))


def compact(r):
    # No gene-level estimate is shown for an empty comparison.
    def effect(v):
        if v['informative']!='TRUE':
            return None
        return [float(v[k]) for k in ('log2FC','lo95','hi95')]+[
            None if v['padj']=='NA' else float(v['padj'])]
    return [r['symbol'],r['gene_id'],*[effect(r[k]) for k in 'bca'],
            r['x']['cook_run'] if r['x']['cook_flag']=='TRUE' else '']


def audit():
    for k,h in PINS.items():
        require(de.sha((META/k).read_bytes())==h,'Changed report input '+k)
    print('Checking gene-level evidence, including filtered and influential rows',flush=True)
    records = de.audit()
    totals = accounting(records)
    require(totals==dict(n=17845,hits=6294,late_only=5710,no_change_call=1471,neither=244,
                         filtered=3806,higher=3153,lower=3141),'Revisit the report narrative')
    samples = de.design()
    require(len(samples)==16 and sum(int(s['reads']) for s in samples)==340194313 and
            sum(int(s['mapped']) for s in samples)==316130867,'Library totals differ')
    print('Checking archived omission summaries and alternative fragment fits',flush=True)
    receipt = json.loads((META/'omission/summary.json').read_bytes())
    raw = lzma.decompress((META/'omission/interaction.tsv.xz').read_bytes())
    require(de.sha(raw)==receipt['sha256']['interaction_stability.tsv'],'Changed omission results')
    omit = de.rows(raw)
    hits = {r['gene_id'] for r in records if de.hit(r)}
    require({r['gene_id'] for r in omit if r['phase9_interaction']=='TRUE'}==hits,'Wrong omission baseline')
    stable = sum(r['gene_id'] in hits and r['shared']=='16' and r['reversals']=='0' for r in omit)
    histogram = json.loads((META/'omission/retention.json').read_bytes())['by_number_of_calls']
    require(stable==6292 and len(histogram)==17 and sum(histogram)==len(hits) and histogram[16]==5272,
            'Omission summary differs')
    with contextlib.redirect_stdout(io.StringIO()):
        alternative = fragments.audit(*fragments.stored())
    require(alternative==json.loads((META/'fragment_fit/overlap.json').read_bytes()) and
            alternative['interaction']['called_same_sign_both']==5787,'Fragment comparison differs')
    print('Reconstructing ranked sets, leading edges and pathway correction',flush=True)
    summary = pathways.review()
    require((summary['tested'],summary['significant'],summary['components'],summary['shared_leading'])
            ==(1403,415,47,16),'Pathway summary differs')
    focus = [r for r in de.d.read(META/'pathways/results.tsv') if r['focus']=='1']
    return records,totals,focus


def fill(template,records,counts,focus):
    table = []
    for symbol in ('MYCN','CDKN1A','TP53','KLF5'):
        r, = [v for v in records if v['symbol']==symbol]
        _,_,a,b,i,_ = compact(r)
        table.append(f'| **{symbol}** | {2**a[0]:.3f} | {2**b[0]:.3f} | {i[0]:+.3f} '
                     f'[{i[1]:+.3f}, {i[2]:+.3f}] | {i[3]:.2g} |')
    paths = [f"| {r['name']} | {r['size']} | {float(r['NES']):+.2f} | {float(r['padj']):.3g} | "
             f"{r['leading_n']} |" for r in focus]
    fields = {k:f'{v:,}' for k,v in counts.items()}
    fields.update(genes='\n'.join(table),pathways='\n'.join(paths))
    require(set(re.findall(r'@@(\w+)@@',template))==fields.keys(),'Template and data fields differ')
    return re.sub(r'@@(\w+)@@',lambda m:fields[m[1]],template)


def payload(records):
    return json.dumps([compact(r) for r in records],allow_nan=False,
                      separators=(',',':')).replace('<',r'\u003c')


def verify_html(page,records):
    require(len(re.findall(r'<h1\b',page))==1,'Expected a single report title')
    require('@@' not in page and '6,294' in page and '17,845' in page,'Incomplete report')
    require(not re.search(r'<(?:img|script|iframe|link)\b[^>]*\b(?:src|href)="(?!data:|#)',page,re.I),
            'External resource dependency')
    for img in IMAGES:
        require(base64.b64encode((ROOT/f'docs/figures/{img}.png').read_bytes()).decode() in page,
                'Figure missing: '+img)
    require(payload(records) in page,'Gene data missing or altered')


def render(dest,quarto,inputs):
    version = subprocess.check_output([quarto,'--version'],text=True).strip()
    require(version==VERSION,'Expected Quarto '+VERSION+', got '+version)
    with tempfile.TemporaryDirectory() as work:
        folder = Path(work)
        for k in IMAGES:
            shutil.copyfile(ROOT/f'docs/figures/{k}.png',folder/(k+'.png'))
        shutil.copyfile(SRC/'style.css',folder/'style.css')
        template = (SRC/'study.qmd').read_text(encoding='utf8')
        qmd = folder/(NAME+'.qmd')
        qmd.write_bytes(fill(template,*inputs).encode())
        script = (SRC/'lookup.js').read_text(encoding='utf8')
        extra = '<script id="gene-data" type="application/json">'+payload(inputs[0])+'</script>\n'
        (folder/'lookup.html').write_bytes((extra+'<script>\n'+script+'\n</script>\n').encode())
        subprocess.run([quarto,'render',qmd.name,'--to','html','--quiet'],cwd=folder,check=True)
        page = (folder/(NAME+'.html')).read_bytes()
        verify_html(page.decode(),inputs[0])
        dest.mkdir(exist_ok=True,parents=True)
        target = dest/(NAME+'.html')
        target.write_bytes(page)
        print('PASS: standalone report, 17,845 gene records and five embedded figures')
        print(target.resolve())


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check',action='store_true',help='Audit evidence without rendering')
    cli.add_argument('--quarto',default='quarto')
    cli.add_argument('--out',type=Path,default=ROOT/'reports')
    args = cli.parse_args()
    inputs = audit()
    if args.check:
        fill((SRC/'study.qmd').read_text(encoding='utf8'),*inputs)
        payload(inputs[0])
        print('PASS: report inputs and narrative counts. No model refits.')
    else:
        render(args.out.resolve(),args.quarto,inputs)
