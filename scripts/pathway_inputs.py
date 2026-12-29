"""Build the prespecified ranking from Phase 9 and audit Reactome v98."""
from collections import Counter, defaultdict
from graphlib import TopologicalSorter
from pathlib import Path
import csv
import gzip
import json
import math
import re
import sys

import review_de as de
from prepare_reference import require

react = de.d.reactome
read = de.d.read
REL = react.OUT/'v98_relations.tsv'
LOCK = react.OUT/'ranking.json'
IMAGE = react.OUT/'fgsea.image'
SOURCE = 'aa3609ee852442899b400bf4817b36311d820883ecd75259ed77531d93d8f1dc'
FILES = ('ranking.tsv','membership.tsv','genes.tsv','eligibility.tsv')


def write(path, fields, rows):
    with path.open('w', encoding='utf8', newline='') as f:
        out = csv.writer(f, delimiter='\t', lineterminator='\n')
        out.writerow(fields.split())
        out.writerows(rows)


def extract(source):
    raw = source.read_bytes()
    require(de.sha(raw)==SOURCE, 'Unexpected Reactome relation source')
    pairs = sorted(line.split('\t') for line in raw.decode().splitlines() if line.startswith('R-HSA-'))
    require(len(pairs)==2905 and all(len(p)==2 and re.fullmatch('R-HSA-[0-9]+',p[1])
                                    for p in pairs), 'Invalid human hierarchy')
    write(REL, 'parent child', pairs)


def ancestors():
    parents = defaultdict(set)
    for r in read(REL):
        parents[r['child']].add(r['parent'])
    tree = {}
    for pid in TopologicalSorter(parents).static_order():
        tree[pid] = set(parents[pid])
        for p in parents[pid]:
            tree[pid].update(tree[p])
    require(len(tree)==2889 and sum(map(len,parents.values()))==2905,'Incomplete hierarchy')
    return tree


def rank(records):
    seen = set()
    ranked = []
    for row in records:
        full = row['gene_id']
        match = re.fullmatch(r'(ENSG[0-9]{11})\.[0-9]+',full)
        require(match and match[1] not in seen, 'Ambiguous gene ID: '+full)
        gene = match[1]
        seen.add(gene)
        r = row['a']
        score = float(r['stat'])
        require(r['gene_id']==full and math.isfinite(score) and 0<=float(r['p'])<=1,
                'Invalid interaction test: '+full)
        ranked.append((gene,score,full,row['symbol'],r['status'],r['informative']))
    return sorted(ranked,key=lambda x:(-x[1],x[0]))


def size_class(n):
    return 'small' if n<15 else 'large' if n>500 else 'eligible'


def prepare(out):
    info = react.audit()
    rows = rank(de.audit())
    genes = {r[0] for r in rows}
    names, sets = {}, defaultdict(set)
    with gzip.open(react.MAP,'rt',encoding='utf8') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            pid = r['pathway_id']
            names[pid] = r['pathway_name']
            sets[pid].add(r['gene_id'])
    require(names.keys()<=ancestors().keys(),'Unknown node')
    annotated = set.union(*sets.values())
    sizes = {p:len(s & genes) for p,s in sets.items()}
    eligible = sorted(p for p,n in sizes.items() if size_class(n)=='eligible')
    out.mkdir(parents=True,exist_ok=True)
    write(out/'ranking.tsv','gene_id stat',(r[:2] for r in rows))
    write(out/'genes.tsv','gene_id stat versioned symbol status informative annotated',
          ((*r,int(r[0] in annotated)) for r in rows))
    write(out/'eligibility.tsv','pathway name original ranked status focus',
          ((p,names[p],len(sets[p]),sizes[p],size_class(sizes[p]),int(p in react.FOCUS))
           for p in sorted(names)))
    write(out/'membership.tsv','pathway gene_id',
          ((p,g) for p in eligible for g in sorted(sets[p] & genes)))
    counts = Counter(r[1] for r in rows)
    tied = sum(n-1 for score,n in counts.items() if score!=0)
    report = dict(phase9_sha256=de.PIN,release=info['release'],map_sha256=info['tsv_sha256'],
                  hierarchy_sha256=de.sha(REL.read_bytes()),image=IMAGE.read_text().strip(),
                  genes=len(rows),ambiguous=0,unmatched=len(genes-annotated),
                  annotated=len(genes & annotated),filtered=sum(r[4]=='filtered' for r in rows),
                  uninformative=sum(r[5]=='FALSE' for r in rows),ties=tied,tie_fraction=tied/len(rows),
                  genes_in_ties=sum(n for n in counts.values() if n>1),
                  sizes=dict(Counter(map(size_class,sizes.values()))),
                  focus={p:sizes[p] for p in react.FOCUS},
                  sha256={k:de.sha((out/k).read_bytes()) for k in FILES})
    if LOCK.exists():
        require(report==json.loads(LOCK.read_bytes()),'Ranking or pathway inputs changed')
    (out/'inputs.json').write_bytes((json.dumps(report,indent=2,sort_keys=True)+'\n').encode())
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='extract':
        extract(Path(sys.argv[2]))
    else:
        require(len(sys.argv)==2 and LOCK.exists(),'Expected an output directory and ranking lock')
        prepare(Path(sys.argv[1]))
