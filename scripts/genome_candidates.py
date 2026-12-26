"""Assemble compact genomic candidates, stopping before Salmon indexing."""
import argparse
from array import array
from bisect import bisect_right
from collections import defaultdict
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

import chr1_candidates as first
from prepare_reference import GENOME, GTF, GIB, core, preflight, require
from scale_results import load, audit

s=first.s
CHROMS=tuple(f'chr{i}' for i in range(1,23))+('chrX','chrY')
GROUPS=CHROMS+('other',)
RAM=6
WINDOW=1200


def pilots():
    one,small=load('chr1_candidates'),load('chr22_scale')
    audit(small)
    require(one['status']=='chr1_candidates_only' and one['chromosome']=='chr1'
            and one['length']==first.LENGTH and one['memory_gib']==RAM
            and one['reference_sha256']==core.hash_file(s.pilot.META/'primary_report.json','sha256')
            and one['seed_length']==s.pilot.K and one['summary']==first.summarize(one,small)
            and all(one[k]==small[k] for k in ('filters','minimap2','args')),
            'Chromosome 1 audit failed')
    print('PASS: chromosome 22 screen and chromosome 1 evidence',one['summary'],flush=True)
    return {'chr1':one,'chr22':small}


def exons(path):
    intervals=defaultdict(lambda:array('I'))
    with gzip.open(path,'rb') as src:
        for line in src:
            if line.startswith(b'#'):
                continue
            fields=line.split(b'\t',5)
            if fields[2]==b'exon':
                intervals[fields[0].decode()].extend((int(fields[3])-1,int(fields[4])))
    return intervals


def chromosomes(path):
    name=None
    with gzip.open(path,'rb') as src:
        for line in src:
            if line.startswith(b'>'):
                if name is not None:
                    yield name,bases
                name=line[1:].split()[0].decode()
                bases=bytearray()
            else:
                bases.extend(line.strip().upper())
    if name is not None:
        yield name,bases


def masked_groups(records,annotations,expected=194):
    seen=set()
    extra=bytearray()
    offsets={}
    for name,bases in records:
        require(name not in seen and bases,'Empty or duplicate genome record')
        seen.add(name)
        coords=annotations.get(name,())
        for i in range(0,len(coords),2):
            a,b=coords[i],coords[i+1]
            require(0<=a<b<=len(bases),'Exon outside contig')
            bases[a:b]=b'N'*(b-a)
        if name in CHROMS:
            require(coords,'Missing chromosome annotations')
            yield name,bases,None
        else:
            # Separator exists only in Python's coverage array. Each FASTA record is separate.
            if extra:
                extra.extend(b'N')
            offsets[name]=(len(extra),len(bases))
            extra.extend(bases)
    require(len(seen)==expected and set(CHROMS)<=seen and set(annotations)<=seen
            and 'chrM' in offsets,'Incomplete primary assembly')
    yield 'other',extra,offsets


def decoys(group,bases,offsets,regions):
    layout=offsets or {group:(0,len(bases))}
    starts=[a for a,_ in layout.values()]
    names=list(layout)
    for a,b in regions:
        i=bisect_right(starts,a)-1
        chrom=names[i]
        start,size=layout[chrom]
        require(start<=a<b<=start+size and b-a>=s.FILTERS['extended']
                and s.shard.ACGT.fullmatch(bases[a:b]),'Invalid genomic decoy')
        yield f'decoy_{chrom}_{a-start}_{b-start}',bases[a:b]


def certify(group,detail,prior,require_original):
    require(detail['queries_checked']==646475 and detail['excluded_shorter_than_50']==102
            and len(detail['batches'])==10,'Incomplete group')
    for i in range(1,11):
        name=f'{group}_all_{i:03d}'
        step=detail['steps'][name]
        original=prior['chr22']['steps'][f'chr22_all_{i:03d}']
        require(step['input_queries']==original['input_queries'] and step['version']==original['version']
                and 0<step['peak_bytes']<=RAM*GIB and step['seconds']>0,'Invalid batch resources or inputs')
        if group in prior and require_original:
            require(detail['batches'][name]['sha256']==prior[group]['batches'][name]['sha256'],
                    'Pilot batch changed')
    if group in prior:
        for arm,values in prior[group]['regions'].items():
            require(all(detail['regions'][arm][k]==v for k,v in values.items()),'Pilot intervals changed')


def process(base,out,group,bases,offsets,recipe,prior,deadline,original):
    target=out/(group+'.fa')
    stamp=out/(group+'.json')
    records=((name,bases[a:a+n]) for name,(a,n) in offsets.items()) if offsets else [(group,bases)]
    mask=s.v.audit.fasta_digest(records)
    key=dict(recipe=recipe,group=group,masked_sha256=mask)
    if stamp.exists():
        detail=json.loads(stamp.read_text())
        digest=detail.pop('sha256')
        require(digest==s.shard.checksum(detail) and detail['key']==key
                and target.is_file() and not target.is_symlink()
                and core.hash_file(target,'sha256')==detail['regions']['extended']['fasta_sha256'],
                f'{group}: saved FASTA or metadata changed')
        certify(group,detail,prior,original)
        print(f'{group}: verified saved candidates',flush=True)
        return detail
    require(not target.is_symlink(),'Unexpected candidate symlink')
    detail=dict(key=key,steps={},regions={},batches={},contigs=len(offsets) if offsets else 1)
    reuse=original and group in prior
    remaining=deadline-time.monotonic()
    if remaining<100 and not reuse:
        return None
    spans=s.screen(base,dict(key=key),bases,detail,seconds=0 if reuse else remaining,
                   chrom=group,memory_gib=RAM,version=recipe['version'],offsets=offsets)
    if spans is None:
        require(not reuse,f'{group}: original pilot checkpoint missing')
        return None
    for arm,regions in spans.items():
        detail['regions'][arm]['fasta_sha256']=s.v.audit.fasta_digest(decoys(group,bases,offsets,regions))
    certify(group,detail,prior,original)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        path=Path(tmp)/'extended.fa'
        s.pilot.write_fasta(path,((n,seq.decode()) for n,seq in decoys(group,bases,offsets,spans['extended'])))
        require(core.hash_file(path,'sha256')==detail['regions']['extended']['fasta_sha256'],
                'Candidate serialization changed')
        require(not target.exists() or target.read_bytes()==path.read_bytes(),'Unexpected existing shard')
        if not target.exists():
            path.rename(target)
    core.atomic_json(stamp,dict(detail,sha256=s.shard.checksum(detail)))
    return detail


def assemble(out,groups):
    require(set(groups)==set(GROUPS) and sum(x['contigs'] for x in groups.values())==194,
            'Cannot assemble incomplete search')
    count=sum(x['regions']['extended']['count'] for x in groups.values())
    bases=sum(x['regions']['extended']['bases'] for x in groups.values())
    require(0<count<=bases//50 and bases<=GIB,'Review unusually large candidate set')
    final=out/'extended.fa'
    require(not final.is_symlink(),'Unexpected final symlink')
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        path=Path(tmp)/'extended.fa'
        with path.open('wb') as dest:
            for group in GROUPS:
                part=out/(group+'.fa')
                require(core.hash_file(part,'sha256')==groups[group]['regions']['extended']['fasta_sha256'],
                        'Shard changed during assembly')
                with part.open('rb') as src:
                    shutil.copyfileobj(src,dest)
        names=set()
        actual=0
        with path.open('rb') as src:
            for line in src:
                if line.startswith(b'>'):
                    require(line not in names,'Duplicate interval ID')
                    names.add(line)
                else:
                    actual+=len(line.strip())
        require((len(names),actual)==(count,bases),'Incorrect candidate FASTA size')
        digest=core.hash_file(path,'sha256')
        if final.exists():
            require(core.hash_file(final,'sha256')==digest,'Existing assembly differs')
        else:
            path.rename(final)
    return dict(count=count,bases=bases,sha256=digest,bytes=final.stat().st_size)


def main():
    import fcntl
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reuse-pilots',action='store_true',help='Require the original chr1 and chr22 checkpoints')
    args=parser.parse_args()
    prior=pilots()
    base=s.pilot.REF/'compact_decoy_v2'
    require(base.resolve()==base and base.is_dir(),'Missing reference workspace')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        preflight(base,Path('/mnt/c'))
        s.pilot.verify_reference(s.pilot.REF)
        subprocess.run(['docker','image','inspect',s.mm.IMAGE],stdout=subprocess.DEVNULL,check=True)
        out=base/'expanded_v1'
        dest=core.ROOT.parent/'work/genome_candidates'
        for folder in (out,dest):
            folder.mkdir(exist_ok=True,parents=True)
            require(folder.resolve()==folder,'Unexpected output directory')
        recipe=dict(image=s.mm.IMAGE,args=s.mm.ARGS,filters=s.FILTERS,k=s.pilot.K,
                    reference=prior['chr1']['reference_sha256'],batch=s.LIMIT,
                    version=prior['chr22']['steps']['chr22_repeat']['version'],layout=1)
        report=dict(status='stopped',started=core.utc(),recipe=recipe,groups={},memory_gib=RAM,
                    revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip())
        path=dest/f'genome-{time.time_ns()}.json'
        try:
            print('Reading GENCODE exon coordinates. No sample files will be opened.',flush=True)
            annotations=exons(s.pilot.REF/GTF)
            deadline=time.monotonic()+WINDOW
            for group,bases,offsets in masked_groups(chromosomes(s.pilot.REF/GENOME),annotations):
                print(f'[{len(report["groups"])+1}/{len(GROUPS)}] {group}',flush=True)
                preflight(base,Path('/mnt/c'))
                detail=process(base,out,group,bases,offsets,recipe,prior,deadline,args.reuse_pilots)
                if detail is None:
                    report.update(status='paused',next_group=group)
                    print(f'PAUSED: {len(report["groups"])}/25 groups complete. Rerun the same command to continue {group}.')
                    return
                report['groups'][group]=dict(contigs=detail['contigs'],regions=detail['regions'],
                    evidence_sha256=core.hash_file(out/(group+'.json'),'sha256'),
                    peak_bytes=max(x['peak_bytes'] for x in detail['steps'].values()),
                    mapper_seconds=round(sum(x['seconds'] for x in detail['steps'].values()),2))
                del bases
            preflight(base,Path('/mnt/c'))
            report['product']=assemble(out,report['groups'])
            report['status']='genome_candidates_only'
            print(report['product'])
            print('PASS: all 194 contigs screened. No Salmon index built or study reads processed.')
        except Exception as exc:
            report['error']=str(exc)
            raise
        finally:
            report['finished']=core.utc()
            core.atomic_json(path,report)
            print(f'Report: {path}',flush=True)


if __name__=='__main__':
    main()
