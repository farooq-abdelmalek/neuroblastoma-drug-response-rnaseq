#!/usr/bin/env python3
"""Screen all primary transcripts on masked chr22. Test candidates on the frozen pilot."""
from collections import Counter
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

import challenge_results as results
import check_capacity
import validate_decoys as v
from prepare_reference import require, core, GIB

pilot, mm, shard = v.pilot, v.compare, v.shard
LIMIT = 65536
FILTERS = {'strict':500, 'extended':v.READ}
ORDER = ('union','strict','extended')


def batches(source,lengths,limit=LIMIT):
    batch={}
    for (header,seq),(name,n) in zip(pilot.fasta(source),lengths.items(),strict=True):
        require(header==[name] and len(seq)==n,'Transcript ID or length mismatch')
        if n>=v.READ:
            batch[name]=seq.encode('ascii')
            if len(batch)==limit:
                yield batch
                batch={}
    if batch:
        yield batch


def consume(record,key,coverage):
    require(record['key']==key and record['run']['input_queries']==key['n']
            and record['run']['version']==key['version'],'Different batch or mapper')
    for name,bitmap in coverage.items():
        stats,spans=record[name]
        require(stats['queries']==key['n'] and stats['seeded_spans']==len(spans)
                and stats['seeded_bases']==sum(b-a for a,b in spans),'Span counts disagree')
        last=-1
        for a,b in spans:
            require(last<a<b<=len(bitmap),'Invalid interval')
            bitmap[a:b]=b'\1'*(b-a)
            last=b


def check_lengths(lengths):
    require(len(lengths)==646577 and sum(lengths.values())==1445864253,'Unexpected reference size')


def screen(base,entry,bases,report,seconds=1200,*,chrom='chr22',memory_gib=4,version=None,offsets=None):
    require(re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)|other',chrom)
            and bool(offsets)==(chrom=='other') and 1<=memory_gib<=8,'Unsupported screen')
    end=time.monotonic()+seconds
    root=base/f'mm2_{chrom}_v1'
    root.mkdir(exist_ok=True)
    require(root.resolve()==root,'Unexpected checkpoint directory')
    lengths=shard.query_lengths(pilot.REF/'primary/tx2gene.tsv')
    expected=sum(n>=v.READ for n in lengths.values())
    check_lengths(lengths)
    done=0
    coverage={name:bytearray(len(bases)) for name in FILTERS}
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        folder=Path(tmp)
        records=((name,bases[a:a+n].decode()) for name,(a,n) in offsets.items()) if offsets else [(chrom,bases.decode())]
        pilot.write_fasta(folder/'masked.fa',records)
        mask=core.hash_file(folder/'masked.fa','sha256')
        require(mask==entry['key']['masked_sha256'],'Different masked chromosome')
        for i,queries in enumerate(batches(shard.SOURCE,lengths),1):
            step=f'{chrom}_all_{i:03d}'
            path=root/(step+'.json')
            key=dict(image=mm.IMAGE,args=mm.ARGS,filters=FILTERS,k=pilot.K,
                     version=version or report['steps']['chr22_repeat']['version'],
                     mask=mask,query=v.audit.fasta_digest(queries.items()),n=len(queries),batch=i)
            cached=path.exists()
            if cached:
                data=json.loads(path.read_text())
                digest=data.pop('sha256')
                require(digest==shard.checksum(data),'Checkpoint checksum failed')
            else:
                if end-time.monotonic()<90:
                    return None
                require(min(shutil.disk_usage(d).free for d in (base,Path('/mnt/c')))>=35*GIB,'Low space')
                pilot.write_fasta(folder/'query.fa',((n,s.decode()) for n,s in queries.items()))
                require(core.hash_file(folder/'query.fa','sha256')==key['query'],'Query serialization changed')
                paf=folder/'hits.paf'
                paf.unlink(missing_ok=True)
                remaining=int(end-time.monotonic())
                if remaining<30:
                    return None
                mm.execute(folder,step,report,budget=min(300,remaining),memory_gib=memory_gib)
                data=dict(key=key,run=report['steps'][step])
                for name,minimum in FILTERS.items():
                    data[name]=mm.inspect(paf,chrom,bases,queries,minimum_span=minimum,offsets=offsets)
                digest=shard.checksum(data)
            consume(data,key,coverage)
            if not cached:
                core.atomic_json(path,dict(data,sha256=digest))
            done+=len(queries)
            report['steps'][step]=data['run']
            report['batches'][step]=dict(sha256=digest,reused=cached)
            report['queries_checked']=done
            print(f'{step} {"reused" if cached else "saved"}: {done:,}/{expected:,} eligible transcripts',flush=True)
    require(done==expected,'Query count mismatch')
    spans={name:[m.span() for m in shard.MATCH.finditer(bits)] for name,bits in coverage.items()}
    for a,b in spans['strict']:
        require(coverage['extended'].count(1,a,b)==b-a,'Extended search lost a strict match')
    report['excluded_shorter_than_50']=len(lengths)-done
    for name,regions in spans.items():
        require((regions or offsets) and list(v.intervals(bases,regions))==regions,'Invalid or masked sequence')
        report['regions'][name]=dict(count=len(regions),bases=sum(b-a for a,b in regions))
    print('Candidate intervals:',json.dumps(report['regions']),flush=True)
    return spans


def score(reads,flags,prior):
    pairs={}
    for i,(group,_) in enumerate(reads):
        key=''.join(flags[name][i] for name in ORDER)
        pairs.setdefault(group,Counter())[key]+=1
    require(set(pairs)==set(prior['paired_counts']),'Panel strata changed')
    print('Distinct templates mapped to transcripts. Lower preferred for genome, higher for transcript.')
    print('group | n | pilot union | strict | extended')
    for group,counts in sorted(pairs.items()):
        def totals(table,index):
            return [sum(n for key,n in table.items() if key[index]==event) for event in v.CODES]
        require(totals(counts,0)==totals(prior['paired_counts'][group],3),'Union replay changed: '+group)
        if group.endswith('/distinct'):
            print(group[:-9],sum(counts.values()),*(totals(counts,i)[0] for i in range(len(ORDER))),sep=' | ')
    return pairs


def audit_decoys(folder,arm,queries,bases,spans,report):
    """Reconcile the FASTA, exact duplicate assignments and Salmon's target count."""
    meta=report['arms'][arm]
    decoys=[v.decoy_name(a,b) for a,b in spans]
    require(len(decoys)==meta['input_decoys'] and
            (folder/'decoys.txt').read_text().splitlines()==decoys,'Decoy list changed')
    expected={}
    first={}
    targets=set()
    for name,seq in queries:
        targets.add(name)
        first.setdefault(seq,name)
    for name,(a,b) in zip(decoys,spans):
        require(name not in targets and shard.ACGT.fullmatch(bases[a:b]),'Invalid decoy record')
        targets.add(name)
        retained=first.setdefault(bases[a:b],name)
        if retained!=name:
            expected[name]=retained
    log=(folder/(arm+'_index.log')).read_text(errors='replace')
    counts=[int(n) for n in re.findall(r'There were (\d+) duplicate decoy sequences',log)]
    info=report.setdefault('decoy_audit',{}).setdefault(arm,{})
    info.update(exact_duplicates=expected,log_counts=counts,observed_pairs={})
    table=folder/'idx/duplicate_clusters.tsv'
    info['cluster_table']=table.is_file()
    if table.is_file():
        with table.open(newline='') as source:
            rows=csv.reader(source,delimiter='\t')
            require(next(rows,None)==['RetainedRef','DuplicateRef'],'Unexpected cluster header')
            candidates=set(decoys)
            for retained,duplicate in rows:
                require(retained in targets and duplicate in targets,'Unknown duplicate cluster ID')
                if duplicate in candidates:
                    require(duplicate not in info['observed_pairs'],'Repeated duplicate assignment')
                    info['observed_pairs'][duplicate]=retained
    n=len(expected)
    require(info['observed_pairs']==expected and (not n or info['cluster_table']),
            f'{arm}: exact decoy matches disagree with duplicate_clusters.tsv')
    require(counts==([n] if n else []),f'{arm}: duplicate count disagrees with index log')
    require(meta['indexed_decoys']+n==len(spans),f'{arm}: unexplained change in decoy count')
    print(f"{arm}: {len(spans):,} candidates = {meta['indexed_decoys']:,} indexed + {n} verified duplicates")


def check_replay(report,previous):
    for key in ('checkpoint','minimap2','args','filters','salmon','queries_checked',
                'excluded_shorter_than_50','regions','regenerated'):
        require(report[key]==previous[key],'Changed discovery inputs or results: '+key)
    def digests(run):
        return {k:x['sha256'] for k,x in run['batches'].items()}
    require(digests(report)==digests(previous) and len(report['batches'])==10,
            'Discovery checkpoints differ from saved screen')


def validate(base,entry,queries,bases,mini,regions,report,previous=None):
    prior=results.load('chr22_challenge')
    labels,regions['union']=v.membership(bases,list(v.intervals(bases,entry['spans'])),mini)
    reads,design=v.panel(bases,labels,queries)
    require(design==prior['design'],'Different source panel')
    report['panel_sha256']=prior['panel_sha256']
    if previous:
        require(report['panel_sha256']==previous['panel_sha256'],'Different retry panel')
    flags={}
    for name in ORDER:
        require(sum(b-a for a,b in regions[name])<=50_818_468,'Unexpected decoy volume')
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            folder=Path(tmp)
            flags[name]=v.run_arm(folder,name,queries,bases,regions[name],reads,report)
            audit_decoys(folder,name,queries,bases,regions[name],report)
            if previous and name in previous['arms']:
                require(report['arms'][name]==previous['arms'][name],name+': prior arm changed')
    require(report['arms']['union']==prior['arms']['union'],'Union sequences or counts changed')
    report['paired_counts']=score(reads,flags,prior)


def main():
    import argparse
    import fcntl
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--retry',action='store_true',help='Require all original search checkpoints')
    retry=parser.parse_args().retry
    base=pilot.REF/'compact_decoy_v2'
    require(base.resolve()==base and base.is_dir(),'Missing pilot workspace')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        v.preflight(base,Path('/mnt/c'))
        shard.check_pilot()
        check_capacity.check(results.load('index_capacity'))
        for image in (mm.IMAGE,pilot.IMAGES['salmon']['image']):
            subprocess.run(['docker','image','inspect',image],stdout=subprocess.DEVNULL,check=True)
        entry, queries, bases=v.audit.verified_inputs()
        bases=bytes(bases)
        report=dict(status='stopped',steps={},arms={},regions={},batches={},arm_order=list(ORDER),
                    checkpoint=entry['sha256'],minimap2=mm.IMAGE,args=mm.ARGS,filters=FILTERS,
                    salmon=pilot.IMAGES['salmon'],started=core.utc(),
                    revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip())
        dest=core.ROOT.parent/'work/scale_chr22'
        dest.mkdir(exist_ok=True,parents=True)
        require(dest.resolve()==dest,'Unexpected report directory')
        path=dest/f'scale-{time.time_ns()}.json'
        try:
            with tempfile.TemporaryDirectory(dir=base) as tmp:
                mini=v.regenerate(Path(tmp),entry,queries,bases,report,memory_gib=4)
            previous=results.load('chr22_scale_stop') if retry else None
            regions=screen(base,entry,bases,report,seconds=0 if retry else 1200)
            if retry:
                require(regions is not None,'Missing original checkpoint. No new discovery started.')
                check_replay(report,previous)
                print('PASS: all ten saved search batches and both interval sets reproduced.')
            if regions is None:
                report['status']='paused'
                print('PAUSED: rerun the same command to continue from saved batches.')
                return
            validate(base,entry,queries,bases,mini,regions,report,previous)
            report['status']='chr22_screen_only'
            print('PASS: chr22 candidate comparison only. No study reads or production index.')
        except Exception as exc:
            report['error']=str(exc)
            raise
        finally:
            report['finished']=core.utc()
            core.atomic_json(path,report)
            print(f'Report: {path}',flush=True)


if __name__=='__main__':
    main()
