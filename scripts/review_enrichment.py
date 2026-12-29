"""Reconcile the Phase 11 export against the frozen Phase 9 evidence offline."""
import argparse
from collections import Counter
import contextlib
import io
import json
import lzma
from pathlib import Path
import tempfile
import zipfile

from pathway_inputs import FILES, de, prepare, read, require, write
from pathway_review import enrichment, finish

DIR = de.ROOT/'metadata/pathways'
PIN = '658a1256387d43c78a9077736a465f4467694e3af793eba7c8cef7447cb2e5b7'
REV = 'ce5efb713ada85f9cd66736b0305342fee98f5aa'
AUDIT = 'audit.json'
PUBLIC = ('results.tsv','links.tsv')
RUN = ('revision.txt','trace.tsv','docker.version','nextflow.version',
       'fit/fgsea.tsv','fit/analysis.log','fit/peak.txt','fit/session.txt')
INPUTS = (*FILES,'inputs.json')
FOCUS = ('R-HSA-69481','R-HSA-3700989')


def verify(content):
    require(set(content)=={*RUN,*PUBLIC,*INPUTS,AUDIT},'Unexpected archive contents')
    audit = json.loads(content[AUDIT])
    require(content['revision.txt'].decode().strip()==REV and audit['hashes']=={
        k:de.sha(b) for k,b in content.items() if k!=AUDIT},'Evidence differs')
    require(b'26.04.9' in content['nextflow.version'] and
            content['fit/analysis.log'].count(b'Warning')==1 and
            b'ties in the preranked stats (4.3%' in content['fit/analysis.log'],
            'Review runtime or warnings')
    return audit


def source(path):
    require(de.sha(path.read_bytes())==PIN,'Unexpected Phase 11 ZIP')
    with zipfile.ZipFile(path) as z:
        require(len(set(z.namelist()))==len(z.namelist()),'Duplicate archive entry')
        content = {k:z.read(k) for k in z.namelist()}
    verify(content)
    return content


def save(name,data,archive):
    target = DIR/name
    if archive and not target.exists():
        target.write_bytes(data)
    require(target.read_bytes()==data,'Archive mismatch: '+name)


def describe(out):
    rows = read(out/'results.tsv')
    sig = [r for r in rows if float(r['padj'])<=.05]
    comp = Counter(r['component'] for r in sig)
    focal = {r['pathway']:r for r in rows if r['focus']=='1'}
    genes = read(out/'genes.tsv')
    labels = {g['gene_id']:g['symbol'] for g in genes}
    ranks = {g['gene_id']:i+1 for i,g in enumerate(genes)}
    edges = [set(focal[k]['leadingEdge'].split(',')) for k in FOCUS]
    shared = edges[0] & edges[1]
    require(set(focal)==set(FOCUS) and all(focal[k] in sig and float(focal[k]['NES'])>0
                                          for k in FOCUS),'Review focal directions')
    sets = {k:set() for k in FOCUS}
    for r in read(out/'membership.tsv'):
        if r['pathway'] in sets:
            sets[r['pathway']].add(r['gene_id'])
    # Descriptive tie diagnostic. Reverse ID order only within equal scores.
    ordered = sorted(reversed(genes),key=lambda g:-float(g['stat']))
    reverse = {g['gene_id']:(i,float(g['stat'])) for i,g in enumerate(ordered)}
    peaks = {}
    for k in FOCUS:
        es,edge = enrichment(reverse,sets[k])
        original = focal[k]['leadingEdge'].split(',')
        peaks[k] = dict(rank=ranks[original[-1]],reverse_tie_ES=round(es,12),
                        edge_symmetric_difference=len(set(original)^set(edge)))
    data = de.restore()
    de.verify_bytes(data)
    effects = {k:{r['gene_id'].split('.')[0]:r for r in de.rows(data[de.TABLES[k]])}
               for k in ('h4','h24','interaction')}
    def paired(g):
        vals = [effects[k][g] for k in effects]
        require(all(v['informative']=='TRUE' for v in vals),'Uninterpretable gene example')
        return [v[t] for v in vals for t in ('log2FC','padj')]
    out_rows = []
    signs = Counter()
    for g in sorted(edges[0]|edges[1],key=ranks.get):
        features = paired(g)
        signs[''.join('+' if float(v)>0 else '-' if float(v)<0 else '0'
                      for v in features[0:4:2])]+=1
        out_rows.append((g,labels[g],ranks[g],int(g in edges[0]),int(g in edges[1]),*features))
    write(out/'focal.tsv','gene_id symbol rank G2M TP53_set h4 q4 h24 q24 interaction q_interaction',out_rows)
    direct = any({r['first'],r['second']}==set(FOCUS) for r in read(out/'links.tsv'))
    return dict(tested=len(rows),significant=len(sig),positive=sum(float(r['NES'])>0 for r in sig),
                negative=sum(float(r['NES'])<0 for r in sig),components=len(comp),
                largest_component=max(comp.values()),flagged_edges=sum(int(r['flagged_n']) for r in sig),
                peaks=peaks,shared_members=len(set.intersection(*sets.values())),shared_leading=len(shared),
                unique_leading=len(out_rows),direct_link=direct,signs_4h_24h=dict(signs))


def review(path=None,archive=False):
    if archive:
        require(path is not None,'Need original ZIP')
        DIR.mkdir(exist_ok=True)
    original = source(path) if path else None
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        out = Path(tmp)
        prepare(out)
        (out/'fit').mkdir()
        receipt = {} if original else json.loads((DIR/'run.json').read_bytes())
        for k in RUN:
            if k=='fit/fgsea.tsv':
                dest = DIR/'fgsea.tsv.xz'
                if archive and not dest.exists():
                    dest.write_bytes(lzma.compress(original[k]))
                data = lzma.decompress(dest.read_bytes())
            else:
                if original:
                    receipt[k] = original[k].decode()
                data = receipt[k].encode()
            (out/k).write_bytes(data)
        save('run.json',(json.dumps(receipt,sort_keys=True,indent=2)+'\n').encode(),archive)
        finish(out)
        regenerated = {k:(out/k).read_bytes() for k in (*RUN,*INPUTS,*PUBLIC,AUDIT)}
        verify(regenerated)
        require(not original or original==regenerated,'Recomputed report differs')
        result = describe(out)
        for k in (*PUBLIC,AUDIT,'focal.tsv'):
            save(k,(out/k).read_bytes(),archive)
        save('summary.json',(json.dumps(result,sort_keys=True,indent=2)+'\n').encode(),archive)
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export',type=Path)
    parser.add_argument('--archive',action='store_true')
    args = parser.parse_args()
    print(json.dumps(review(args.export,args.archive),indent=2))
    print('PASS: ranked inputs, 1,403 pathway results, overlap groups and focal genes reconciled.')
