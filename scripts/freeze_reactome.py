"""Reproduce the v98 human Ensembl gene mapping before expression tests."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/'metadata/reactome'
MAP = OUT/'v98_human.tsv.gz'
LOCK = OUT/'v98.json'
URL = 'https://download.reactome.org/98/Ensembl2Reactome_All_Levels.txt'
SHA = '3f6ed306adf9e87716644b12d2dfbf425b79d2e7ea3d8749181214930b132616'
FOCUS = {'R-HSA-3700989':424,'R-HSA-69481':171}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def extract(source):
    digest = hashlib.sha256()
    pairs = set()
    for line in source:
        digest.update(line)
        if not line.startswith(b'ENSG') or b'\tR-HSA-' not in line:
            continue
        gene,pid,_,name,_,species = line.decode().rstrip('\r\n').split('\t')
        require(species=='Homo sapiens', 'Species mismatch')
        pairs.add((gene,pid,name))
    require(digest.hexdigest()==SHA, 'Unexpected Reactome release or incomplete file')
    return ('gene_id\tpathway_id\tpathway_name\n'+''.join(
        '\t'.join(item)+'\n' for item in sorted(pairs,key=lambda x:(x[1],x[0])))).encode()


def describe(data):
    lines = data.decode().splitlines()
    require(lines[0]=='gene_id\tpathway_id\tpathway_name', 'Invalid header')
    names,genes,counts = {},set(),Counter()
    last = ('','')
    for line in lines[1:]:
        g,p,name = line.split('\t')
        require(re.fullmatch(r'ENSG[0-9]{11}',g) and re.fullmatch(r'R-HSA-[0-9]+',p)
                and (p,g)>last and name and names.setdefault(p,name)==name,'Invalid mapping')
        last = p,g
        genes.add(g)
        counts[p]+=1
    require((len(genes),len(names),len(lines)-1)==(13193,2843,160436) and
            all(counts[p]==n for p,n in FOCUS.items()),'Mapping totals changed')
    return dict(release=98,release_month='2026-10',frozen='2026-12-28',
                doi='10.5281/zenodo.24067822',source=URL,source_sha256=SHA,
                tsv_sha256=hashlib.sha256(data).hexdigest(),
                genes=len(genes),pathways=len(names),pairs=len(lines)-1,
                focus_before_intersection=FOCUS)


def audit():
    data = gzip.decompress(MAP.read_bytes())
    info = describe(data)
    require(info==json.loads(LOCK.read_text()), 'Changed Reactome archive')
    return info


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,help='Rebuild from the complete official TSV')
    args = parser.parse_args()
    if args.source:
        with args.source.open('rb') as stream:
            data = extract(stream)
        info = describe(data)
        OUT.mkdir(exist_ok=True)
        if MAP.exists() or LOCK.exists():
            require(audit()==info,'Local freeze differs')
        else:
            MAP.write_bytes(gzip.compress(data,compresslevel=9,mtime=0))
            LOCK.write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print('PASS: Reactome v98',audit())
