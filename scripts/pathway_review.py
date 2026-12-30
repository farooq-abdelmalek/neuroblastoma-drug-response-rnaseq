"""Verify every score, leading edge and BH value, then describe pathway overlap."""
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
import sys
import zipfile

from pathway_inputs import LOCK, FILES, ancestors, de, read, require, write


def enrichment(ranking, members):
    """Weighted running sum evaluated at the two sides of each hit."""
    hits = sorted((ranking[g][0],g,abs(ranking[g][1])) for g in members)
    mass = math.fsum(h[2] for h in hits)
    misses = len(ranking)-len(hits)
    require(misses>0 and mass>0,'Degenerate pathway')
    total = 0.
    high = low = 0.
    for i,(pos,_,weight) in enumerate(hits):
        before = total/mass - (pos-i)/misses
        total += weight
        after = total/mass - (pos-i)/misses
        if before<low:
            low,left = before,i
        if after>high:
            high,right = after,i
    if high==-low:
        return 0.,[]
    if high>-low:
        return high,[h[1] for h in hits[:right+1]]
    return low,[h[1] for h in hits[left:][::-1]]


def check(rows, sets, ranking):
    require(len(rows)==len(sets) and {r['pathway'] for r in rows}==sets.keys(),
            'Missing or repeated result')
    pvals = [float(r['pval']) for r in rows]
    require(all(0<p<=1 for p in pvals),'Invalid pathway p-value')
    for r,q in zip(rows,de.d.bh(pvals,len(rows)),strict=True):
        pid = r['pathway']
        score,edge = enrichment(ranking,sets[pid])
        nes = float(r['NES'])
        require(int(r['size'])==len(sets[pid]) and math.isfinite(nes) and score*nes>0 and
                math.isclose(score,float(r['ES']),abs_tol=1e-10) and
                math.isclose(q,float(r['padj']),rel_tol=1e-10) and
                r['leadingEdge']==','.join(edge), 'Pathway audit failed: '+pid)
        err = r['log2err']
        require(err=='NA' or (0<=float(err)<math.inf),'Invalid Monte Carlo error')


def groups(rows,tree):
    """Descriptive connected components after multiple-testing correction."""
    active = {r['pathway']:r for r in rows if float(r['padj'])<=.05}
    edges = {p:set(r['leadingEdge'].split(',')) for p,r in active.items()}
    roots = {p:p for p in active}
    def root(p):
        while roots[p]!=p:
            p = roots[p]
        return p
    links = []
    for a,b in combinations(sorted(active),2):
        if float(active[a]['NES'])*float(active[b]['NES'])<0:
            continue
        overlap = len(edges[a] & edges[b])
        if not overlap:
            continue
        related = a in tree[b] or b in tree[a]
        similarity = overlap/len(edges[a] | edges[b])
        if related or similarity>=.5:
            links.append((a,b,int(related),overlap,similarity))
            x,y = sorted((root(a),root(b)))
            roots[y] = x
    return {p:root(p) for p in active},links


def finish(out):
    manifest = json.loads(LOCK.read_bytes())
    require(json.loads((out/'inputs.json').read_bytes())==manifest and
            all(de.sha((out/k).read_bytes())==manifest['sha256'][k] for k in FILES),
            'Changed ranking or mapping')
    trace = read(out/'trace.tsv')
    require(len(trace)==1 and trace[0]['name']=='PATHWAYS' and trace[0]['exit']=='0' and
            trace[0]['status'] in {'COMPLETED','CACHED'},'Unexpected task trace')
    require('fgsea_1.36.2' in (out/'fit/session.txt').read_text(encoding='utf8'),
            'Wrong fgsea version')
    genes = read(out/'genes.tsv')
    ranking = {r['gene_id']:(i,float(r['stat'])) for i,r in enumerate(genes)}
    labels = {r['gene_id']:r for r in genes}
    sets = defaultdict(set)
    for r in read(out/'membership.tsv'):
        sets[r['pathway']].add(r['gene_id'])
    meta = {r['pathway']:r for r in read(out/'eligibility.tsv')}
    rows = read(out/'fit/fgsea.tsv')
    check(rows,sets,ranking)
    clusters,links = groups(rows,ancestors())
    write(out/'links.tsv','first second ancestor_related shared jaccard',links)
    rows.sort(key=lambda r:(float(r['padj']),float(r['pval']),r['pathway']))
    table,focus = [],{}
    for r in rows:
        pid = r['pathway']
        lead = [labels[g] for g in r['leadingEdge'].split(',')]
        item = dict(pathway=pid,name=meta[pid]['name'],focus=meta[pid]['focus'],
                    **{k:r[k] for k in ('size','ES','NES','pval','padj','log2err')},
                    component=clusters.get(pid,''),leading_n=len(lead),
                    flagged_n=sum(g['informative']=='FALSE' for g in lead),
                    leadingEdge=r['leadingEdge'],symbols=','.join(g['symbol'] for g in lead))
        table.append(item)
        if item['focus']=='1':
            focus[pid] = {k:v for k,v in item.items() if k not in ('leadingEdge','symbols')}
    require(set(focus)==set(manifest['focus']),'Missing focal result')
    write(out/'results.tsv',' '.join(table[0]),(r.values() for r in table))
    files = [*FILES,'inputs.json','revision.txt','docker.version','nextflow.version',
             'trace.tsv','fit/fgsea.tsv','fit/session.txt','fit/analysis.log','fit/peak.txt',
             'results.tsv','links.tsv']
    summary = dict(tested=len(rows),significant=len(clusters),components=len(set(clusters.values())),
                   missing_log2err=sum(r['log2err']=='NA' for r in rows),focus=focus)
    print(json.dumps(summary,indent=2))
    summary['hashes'] = {k:de.sha((out/k).read_bytes()) for k in files}
    (out/'audit.json').write_bytes((json.dumps(summary,indent=2)+'\n').encode())
    with zipfile.ZipFile(out/'review.zip','x',compression=zipfile.ZIP_DEFLATED) as z:
        for k in [*files,'audit.json']:
            z.write(out/k,k)
    print('PASS: all pathway scores, leading edges and BH values reconciled. Review leading-edge genes in results.tsv and pathway overlap in links.tsv.')


if __name__=='__main__':
    finish(Path(sys.argv[1]))
