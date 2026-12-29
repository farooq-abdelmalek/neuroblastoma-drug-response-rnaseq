"""Recheck both sensitivity fits, reconstruct all paired tables and summarize their overlap."""
import argparse
import json
import lzma
from pathlib import Path
import tempfile
import zipfile

import check_fragment_fit as c
from check_fragment_fit import ROOT, KEYS, d, review, require
from review_omission import compare as equal

PIN = 'c606057377b734aa0acae6f123c91cfb3dbdfa2fb6233c5b43b2e95078476e74'
RECEIPT = '55730456437262fe54c43b223d24f81a57207d041e414860f6ccc9ab203125d9'
REV = 'c1b45f2bca416ccd7bd10b62612a2ceb6c884701'
DEST = ROOT/'metadata/fragment_fit'
BIG = {f'{m}/fit/{k}.tsv':f'{m}_{k}.tsv.xz' for m in c.f.PINS for k in (*KEYS,'zeros','counts')}
PAIRED = {k+'_comparison.tsv' for k in KEYS}


def export(path):
    require(d.qc.digest(path)==PIN,'Expected the original fragment comparison ZIP')
    with zipfile.ZipFile(path) as z:
        content = z.read('summary.json')
        require(review.sha(content)==RECEIPT,'Unexpected summary')
        names = json.loads(content)['sha256']
        require(sorted(z.namelist())==sorted([*names,'summary.json']),'Unexpected contents')
        files = {k:z.read(k) for k in names}
        require(all(review.sha(files[k])==v for k,v in names.items()),'Changed files')
    return content,files


def stored():
    content = (DEST/'summary.json').read_bytes()
    require(review.sha(content)==RECEIPT,'Changed archive receipt')
    files = {k:v.encode() for k,v in json.loads((DEST/'records.json').read_text(encoding='utf8')).items()}
    for k,name in BIG.items():
        files[k] = lzma.decompress((DEST/name).read_bytes())
    return content,files


def archive(content,files,stats):
    small = {k:v.decode() for k,v in files.items() if k not in BIG and k not in PAIRED}
    blobs = dict()
    blobs['summary.json'] = content
    blobs['records.json'] = (json.dumps(small,indent=2)+'\n').encode()
    blobs['overlap.json'] = (json.dumps(stats,indent=2,allow_nan=False)+'\n').encode()
    for k,name in BIG.items():
        blobs[name] = lzma.compress(files[k],preset=4)
    require(max(map(len,blobs.values())) < 1024**2,'Archive member too large')
    DEST.mkdir(exist_ok=True)
    for k,v in blobs.items():
        target = DEST/k
        if target.exists():
            require(target.read_bytes()==v,'Refusing to overwrite '+k)
        else:
            target.write_bytes(v)


def overlap(rows):
    hits = [r for r in rows if r['discovery_150']=='TRUE']
    def called(r,m):
        return r['discovery_'+m]=='TRUE'
    def same(r,m):
        return (r['informative_150']==r['informative_'+m]=='TRUE'
                and float(r['log2FC_150'])*float(r['log2FC_'+m])>0)
    ms = ('140','190')
    both = [r for r in hits if all(called(r,m) for m in ms)]
    counts = dict(primary=len(hits),both=len(both),
                  only_140=sum(called(r,'140') and not called(r,'190') for r in hits),
                  only_190=sum(called(r,'190') and not called(r,'140') for r in hits),
                  neither=sum(not any(called(r,m) for m in ms) for r in hits),
                  same_sign_both=sum(all(same(r,m) for m in ms) for r in hits),
                  called_same_sign_both=sum(all(same(r,m) for m in ms) for r in both))
    require(sum(counts[k] for k in ('both','only_140','only_190','neither'))==len(hits),'Overlap mismatch')
    counts['reversals'] = {m:[r['gene_id'] for r in hits if r['reversal_'+m]=='TRUE'] for m in ms}
    return counts


def audit(content,files):
    require(review.sha(content)==RECEIPT,'Changed receipt')
    receipt = json.loads(content)
    hashes = receipt['sha256']
    require(set(files) in (set(hashes),set(hashes)-PAIRED) and
            all(review.sha(v)==hashes[k] for k,v in files.items()),'Incomplete or changed evidence')
    inputs = json.loads(files['inputs.json'])
    qc = d.qc.load()
    require(inputs==receipt['inputs'] and inputs['revision']==REV and inputs['phase9_audit']==review.AUDIT
            and inputs['phase9_zip']==review.PIN and inputs['qc_sha256']==d.qc.PIN
            and inputs['filter_sha256']==qc['files']['qc/gene_filter.tsv']
            and inputs['map_sha256']==qc['inputs']['map_sha256']
            and inputs['images']=={k:v['image'] for k,v in qc['inputs']['images'].items()}
            and inputs['primary_quant']==c.f.primary.PIN
            and inputs['fragment_reports']=={str(k):v for k,v in c.f.PINS.items()}
            and inputs['fragment_summary']==c.f.audit()
            and inputs['files']=={k:d.qc.digest(ROOT/k) for k in c.SOURCES},'Wrong sources or analysis code')
    records = review.audit()
    models,stats = {},{}
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for k,v in files.items():
            dest = root/k
            require(dest.resolve().is_relative_to(root.resolve()),'Invalid path')
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(v)
        for m in c.f.PINS:
            folder = root/str(m)
            c.check_import(folder,m)
            tabs,s = c.validate_rows(folder/'fit',records,m)
            models[m] = tabs
            checks = {k:c.compare([r[v] for r in records],tabs[k]) for k,v in KEYS.items()}
            require(equal(receipt['refits'][str(m)],dict(fit=s,comparisons=checks)),'Refit results differ')
        for k in KEYS:
            rows = list(c.paired_rows(records,models,k))
            name = k+'_comparison.tsv'
            c.o.write_table(root/name,rows)
            require(d.qc.digest(root/name)==hashes[name],'Paired estimates differ: '+k)
            stats[k] = overlap(rows)
            print(k,stats[k],flush=True)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--export',type=Path,help='Also verify a local review.zip')
    parser.add_argument('--archive',action='store_true',help='Install the reviewed evidence once')
    args = parser.parse_args()
    require(not args.archive or args.export is not None,'Archiving requires the original export')
    if args.export:
        content,files = export(args.export)
        if args.archive:
            archive(content,files,audit(content,files))
    content,files = stored()
    stats = audit(content,files)
    require(stats==json.loads((DEST/'overlap.json').read_text()),'Overlap archive changed')
    print('PASS: both refits, all three contrasts and 17,845 paired gene records per contrast')


if __name__=='__main__':
    main()
