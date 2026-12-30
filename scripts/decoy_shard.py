#!/usr/bin/env python3
"""Build the chr22 compact-decoy shard against the entire verified transcriptome."""
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import tempfile
import time

import index_pilot as pilot
from prepare_reference import core, GIB, GTF, GENOME, require, preflight

IMAGE = (pilot.META/'mashmap2.image').read_text().strip()
SOURCE = pilot.REF/'primary/primary.fa.gz'
RECIPE = dict(image=IMAGE, version_tag='2.0--h9dd4a16_2',
              chromosome='chr22', segment=500, identity=80, filter='map',
              k=pilot.K, threads=4, memory_gib=8, search_budget_seconds=1200,
              batch_size=16384, batch_format=1)
MATCH = re.compile(b'\x01+')
ACGT = re.compile(rb'[ACGT]+')
BACKGROUND_SIZE = 65536


def query_lengths(path):
    sizes = {}
    with path.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            name, size = row['transcript_id'], int(row['length'])
            require(name not in sizes and size>0,'Invalid transcript count or length')
            sizes[name]=size
    require(sizes,'Empty query set')
    return sizes


def legacy_regions(path, target, size, queries, *, expected_mapped=None):
    """Translate MashMap 2 zero-based inclusive target endpoints to half-open spans."""
    covered = bytearray(size)
    hits = 0
    names = set()
    with path.open() as f:
        for line in f:
            a = line.split()
            require(len(a)==10 and a[0] in queries and a[5]==target and a[4] in ('+','-'),
                    'Unexpected MashMap 2 record')
            qsize, qstart, qend = map(int,a[1:4])
            tsize,start,end = map(int,a[6:9])
            identity = float(a[9])
            require(qsize==queries[a[0]] and tsize==size and qsize>=500
                    and 0<=qstart<=qend<=qsize and 0<=start<=end<size
                    and math.isfinite(identity) and 0<=identity<=100,
                    'Invalid MashMap 2 coordinates or identity')
            covered[start:end+1] = b'\x01'*(end-start+1)
            hits += 1
            names.add(a[0])
    require(expected_mapped is None or len(names)==expected_mapped,
            'Mapped transcript count differs from the output')
    return hits, [m.span() for m in MATCH.finditer(covered)]


def map_command(folder, source=None, *, name):
    query = '/query.fa.gz' if source is not None else 'query.fa'
    cmd = ['docker','run','--rm','--name',name,'--pull=never','--network','none',
           '--cpus=4','--memory=8g','--memory-swap=8g',
           '--user',f'{os.getuid()}:{os.getgid()}','-e','HOME=/tmp',
           '-v',f'{folder}:/pilot','-w','/pilot']
    if source is not None:
        cmd += ['-v',f'{source}:/query.fa.gz:ro']
    # Bound output growth and keep an elapsed-time budget for the first full-query shard.
    # Shells can differ in ulimit units; this bound is at most 1 GiB for these units.
    shell = ('ulimit -f 1048576\n'
             'status=0\n"$@" || status=$?\n'
             'if test -r /sys/fs/cgroup/memory.peak; then echo PEAK=$(cat /sys/fs/cgroup/memory.peak); fi\n'
             'exit "$status"')
    return cmd+[IMAGE,'sh','-ec',shell,'runner','mashmap','-r','masked.fa','-q',query,'-t','4','--pi','80',
                '-s','500','-f','map','-o','hits.paf']


def sketch_stats(log):
    """Read the actual MashMap 2 settings. Its window is in k-mers, not bases."""
    settings = {}
    for label,key in [('Kmer size','kmer'),('Window size','window'),('Segment length','segment')]:
        value = re.search(r'(?im)^\s*'+label+r'\s*=\s*(\d+)',log)
        if not value:
            return {}
        settings[key] = int(value[1])
    settings['kmers_per_segment'] = settings['segment']-settings['kmer']+1
    counts = re.search(r'total input reads\]\s*=\s*\[(\d+),\s*(\d+),\s*(\d+)\]',log)
    if counts:
        settings.update(zip(('mapped','eligible','total'),map(int,counts.groups())))
    return settings


def map2(folder, step, evidence, *, source=None, logdir=None, deadline=None):
    name=f'ngp-decoy-{os.getpid()}-{time.time_ns()}'
    cmd=map_command(folder,source,name=name)
    log=(logdir if logdir else folder)/(step+'.log')
    start=time.monotonic()
    if deadline is None:
        deadline=start+RECIPE['search_budget_seconds']
    print(f'{step}: MashMap 2 (8 GiB, 4 CPUs, {deadline-start:.0f} s remaining)',flush=True)
    expired=False
    with log.open('wb') as out:
        child=subprocess.Popen(cmd,stdout=out,stderr=subprocess.STDOUT)
        try:
            while True:
                remaining=deadline-time.monotonic()
                if remaining<=0:
                    expired=True
                    break
                try:
                    child.wait(timeout=min(60,remaining))
                    break
                except subprocess.TimeoutExpired:
                    hits=folder/'hits.paf'
                    size=hits.stat().st_size if hits.exists() else 0
                    print(f'{step}: {time.monotonic()-start:.0f} seconds, {size/1048576:.1f} MiB of mappings written',flush=True)
        finally:
            if child.poll() is None:
                # Stop only this uniquely named disposable container before removing its work directory.
                try:
                    subprocess.run(['docker','stop','--time','10',name],timeout=30,
                                   stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=False)
                    child.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    child.kill()
                    child.wait()
    with log.open('rb') as f:
        head=f.read(5000).decode(errors='replace')
        f.seek(max(0,log.stat().st_size-5000))
        tail=f.read().decode(errors='replace')
    peak=re.search(r'PEAK=(\d+)',tail)
    record=dict(command=cmd[cmd.index('mashmap'):],seconds=round(time.monotonic()-start,2),
                peak_bytes=int(peak[1]) if peak else None,exit_code=child.returncode,
                time_budget_exceeded=expired,sketch=sketch_stats(head+'\n'+tail))
    evidence['steps'][step]=record
    if expired or child.returncode:
        raise RuntimeError(f'{step}: exit {child.returncode} after {record["seconds"]} s; budget exceeded={expired}. Log: {log}\n{tail}')
    print(json.dumps(record),flush=True)
    if not step.startswith('chr22_') or 'total' not in record['sketch']:
        print(tail,flush=True)
    return record['sketch']


def check_sketch(stats, expected_total, expected_eligible):
    require(stats and stats['segment']==500 and stats['kmer']==16,
            'Unexpected or missing MashMap 2 settings. Inspect the printed log.')
    require(0<stats['window']<=stats['kmers_per_segment'],
            'MashMap 2 window does not fit in a query segment')
    require(stats.get('total')==expected_total and stats.get('eligible')==expected_eligible,
            'Unexpected MashMap 2 input counts. Inspect the log.')


def query_batches(source, lengths, limit):
    """Consume FASTA and tx2gene in lockstep. Never split a transcript."""
    batch = []
    for (header,seq),(name,size) in zip(pilot.fasta(source),lengths.items(),strict=True):
        require(header==[name] and len(seq)==size, 'FASTA and tx2gene disagree')
        if size>=RECIPE['segment']:
            batch.append((name,seq))
            if len(batch)==limit:
                yield batch
                batch=[]
    if batch:
        yield batch


def checksum(data):
    return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def batch_map(work, cache, source, lengths, size, evidence, logdir):
    """Return a union of completed batches or None at a safe stopping point."""
    cache.mkdir(exist_ok=True)
    require(cache.resolve()==cache,'Unexpected checkpoint directory')
    limit=RECIPE['batch_size']
    total=sum(n>=RECIPE['segment'] for n in lengths.values())
    batches=math.ceil(total/limit)
    mask=core.hash_file(work/'masked.fa','sha256')
    covered=bytearray(size)
    done=hits=0
    deadline=None
    margin=90
    evidence['checkpoints']={}
    for i,records in enumerate(query_batches(source,lengths,limit),1):
        step=f'chr22_{i:03d}'
        path=cache/(step+'.json')
        query=work/'query.fa'
        pilot.write_fasta(query,records)
        sizes={name:len(seq) for name,seq in records}
        key=dict(recipe=RECIPE,reference=evidence['reference'],masked_sha256=mask,
                 query_sha256=core.hash_file(query,'sha256'),batch=i)
        cached=path.exists()
        if cached:
            require(path.resolve()==path,'Unexpected checkpoint path')
            entry=json.loads(path.read_text())
            digest=entry.pop('sha256')
            require(digest==checksum(entry) and entry['key']==key,
                    f'Changed checkpoint or different inputs: {path}')
        else:
            if deadline is None:
                deadline=time.monotonic()+RECIPE['search_budget_seconds']
            elif deadline-time.monotonic()<margin:
                return None
            paf=work/'hits.paf'
            paf.unlink(missing_ok=True)
            stats=map2(work,step,evidence,logdir=logdir,deadline=deadline)
            check_sketch(stats,len(records),len(records))
            count,spans=legacy_regions(paf,'chr22',size,sizes,expected_mapped=stats['mapped'])
            entry=dict(key=key,run=evidence['steps'][step],revision=evidence['revision'],
                       records=count,spans=spans)
            digest=checksum(entry)
        run=entry['run']
        stats=run['sketch']
        check_sketch(stats,len(records),len(records))
        require(run['exit_code']==0 and not run['time_budget_exceeded'] and stats['window']==10
                and 0<=stats['mapped']<=min(len(records),entry['records'])
                and bool(entry['spans'])==bool(entry['records'])==bool(stats['mapped']),
                f'Invalid mapping evidence for {step}')
        previous=-1
        for left,right in entry['spans']:
            require(previous<left<right<=size,'Invalid checkpoint interval')
            covered[left:right]=b'\x01'*(right-left)
            previous=right
        if not cached:
            core.atomic_json(path,dict(entry,sha256=digest))
            margin=max(margin,run['seconds']*1.5)
        evidence['steps'][step]=run
        evidence['checkpoints'][step]=dict(sha256=digest,revision=entry['revision'],
                                            reused=cached,records=entry['records'])
        hits+=entry['records']
        done+=len(records)
        evidence['verified_queries']=done
        action='reused' if cached else 'saved'
        print(f'[{i}/{batches}] {action} | {done:,}/{total:,} transcripts checked',flush=True)
    require(done==total and hits>0,'Incomplete query set or no chr22 hits')
    return hits,[m.span() for m in MATCH.finditer(covered)]


def synthetic_control(folder, evidence, logdir):
    def align_control(work,step,ev):
        # Reproduce the original search to capture the automatic window on this binary.
        original=work/'diagnostic'
        original.mkdir()
        for name in ('masked.fa','query.fa'):
            shutil.copyfile(work/name,original/name)
        before=map2(original,'tiny_reference_diagnostic',ev,logdir=logdir)
        ev['tiny_reference_output_bytes']=(original/'hits.paf').stat().st_size
        if before and before['window']>before['kmers_per_segment']:
            print('Confirmed: the tiny reference selected a window larger than the available k-mers.',flush=True)
        # Keep the entire test region and all four queries unchanged. The second contig
        # influences the mapper's reference-size estimate only. It cannot pass the test.
        background=''.join(random.Random(2509).choices('ACGT',k=BACKGROUND_SIZE))
        pilot.write_fasta(work/'background.fa',[('background',background)])
        with (work/'masked.fa').open('ab') as out:
            out.write((work/'background.fa').read_bytes())
        ev['control_background_bases']=BACKGROUND_SIZE
        stats=map2(work,step,ev,logdir=logdir)
        check_sketch(stats,4,4)

    def control_hits(path,target,size,tx):
        # Only the true similar transcript can supply the known genomic control.
        with path.open() as hits:
            for line in hits:
                a=line.split()
                require(len(a)==10 and a[0]=='similar1' and a[5]==target and a[4]=='+',
                        'Unexpected synthetic mapping. Inspect control output.')
        return legacy_regions(path,target,size,{key:len(seq) for key,seq in tx.items()})

    pilot.synthetic(folder,evidence,aligner=align_control,region_parser=control_hits)


def write_decoys(out, chrom, bases, spans):
    """Split at masked/unknown bases so separate regions never form artificial junctions."""
    n=bp=0
    with (out/'decoys.fa.gz').open('wb') as raw, \
         gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0,compresslevel=5) as fasta, \
         (out/'intervals.tsv').open('w',encoding='ascii',newline='') as tsv:
        tsv.write('decoy_id\tchromosome\tstart0\tend0\n')
        for start,end in spans:
            require(0<=start<end<=len(bases),'Invalid merged interval')
            for match in ACGT.finditer(bases,start,end):
                left,right=match.span()
                if right-left<pilot.K:
                    continue
                name=f'decoy_{chrom}_{left}_{right}'
                tsv.write(f'{name}\t{chrom}\t{left}\t{right}\n')
                fasta.write(b'>'+name.encode()+b'\n')
                for pos in range(left,right,80):
                    fasta.write(bases[pos:min(pos+80,right)]+b'\n')
                n+=1
                bp+=right-left
    require(n>0 and bp>0,'No usable decoy sequences')
    return dict(decoy_records=n,decoy_bases=bp)


def check_pilot():
    p=json.loads((pilot.META/'pilot_result.json').read_text())
    require(p['status']=='pilot_only' and p['images']==pilot.IMAGES,'Unexpected pilot evidence')
    require(p['steps']['synthetic_quant']['runtime_sha256']==core.hash_file(pilot.SALMON_RUNTIME,'sha256'),
            'Salmon runtime changed after validation')
    require(p['synthetic']==dict(processed=16000,mapped=14000,decoy_fragments=2000,
            counts=dict(unique1=12000.0,copy1=1000.0,copy2=1000.0,similar1=0.0)),
            'Unexpected synthetic pilot')


def main():
    import fcntl
    base=pilot.REF/'compact_decoy_v2'
    base.mkdir(exist_ok=True)
    require(base.resolve()==base,'Unexpected decoy directory')
    logs=core.ROOT.parent/'work/decoy_shard'
    logs.mkdir(parents=True,exist_ok=True)
    require(logs.resolve()==logs,'Unexpected log directory')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        preflight(base,Path('/mnt/c'))
        pilot.verify_reference(pilot.REF)
        check_pilot()
        dest=base/'chr22'
        reference=json.loads((pilot.META/'primary_report.json').read_text())['products']
        if dest.exists():
            require(dest.resolve()==dest,'Unexpected existing shard')
            existing=json.loads((dest/'report.json').read_text())
            require(existing['recipe']==RECIPE and existing['reference']==reference,'Shard source or recipe changed')
            for name in ('decoys.fa.gz','intervals.tsv'):
                require(core.hash_file(dest/name,'sha256')==existing['products'][name],'Shard product changed')
            print('PASS: existing chr22 shard verified')
            print(json.dumps(existing,indent=2))
            return
        require(re.fullmatch(r'quay.io/biocontainers/mashmap@sha256:[0-9a-f]{64}',IMAGE),'Invalid image')
        require(shutil.disk_usage(base).free>=36*GIB,'Insufficient working space')
        evidence=dict(status='in_progress',recipe=RECIPE,reference=reference,steps={},started=core.utc(),
                      revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip())
        stamp=str(time.time_ns())
        logdir=logs/stamp
        logdir.mkdir()
        try:
            subprocess.run(['docker','info','--format','{{.ServerVersion}}'],check=True)
            if subprocess.run(['docker','image','inspect',IMAGE],stdout=subprocess.DEVNULL,
                              stderr=subprocess.DEVNULL).returncode:
                subprocess.run(['docker','pull',IMAGE],check=True)
            with tempfile.TemporaryDirectory(dir=base) as tmp:
                stage=Path(tmp)
                synthetic=stage/'synthetic'
                synthetic.mkdir()
                synthetic_control(synthetic,evidence,logdir)
                print('Preparing chr22 against all transcript models',flush=True)
                lengths=query_lengths(pilot.REF/'primary/tx2gene.tsv')
                require(len(lengths)==646577 and sum(lengths.values())==1445864253,'Query manifest differs from reference')
                elig={k:v for k,v in lengths.items() if v>=500}
                bases=pilot.chromosome(pilot.REF/GENOME,'chr22')
                before=bases.count(b'N')
                local_ids=pilot.mask(bases,pilot.REF/GTF,'chr22')
                require((len(bases),bases.count(b'N')-before,len(local_ids))==(50818468,4486302,15002),
                        'chr22 masking changed')
                work=stage/'map'
                work.mkdir()
                pilot.write_fasta(work/'masked.fa',[('chr22',bases.decode())])
                print(f'Query set: {len(elig):,} eligible transcripts ({sum(elig.values()):,} bases)',flush=True)
                require((len(elig),sum(elig.values()))==(582422,1423014122),'Eligible set changed')
                result=batch_map(work,base/'chr22_checkpoints',SOURCE,lengths,len(bases),evidence,logdir)
                if result is None:
                    evidence.update(status='paused',finished=core.utc())
                    core.atomic_json(logdir/'paused.json',evidence)
                    print('PAUSED: verified batches saved. Run the same command to continue.')
                    return
                hits,spans=result
                product=stage/'result'
                product.mkdir()
                evidence['chr22']=dict(eligible_transcripts=len(elig),eligible_bases=sum(elig.values()),
                    same_chromosome_eligible=sum(t in local_ids for t in elig),records=hits,
                    merged_spans=len(spans),span_bases=sum(b-a for a,b in spans),
                    **write_decoys(product,'chr22',bases,spans))
                evidence['products']={p.name:core.hash_file(p,'sha256') for p in product.iterdir()}
                evidence['status']='complete_shard_only'
                evidence['finished']=core.utc()
                core.atomic_json(product/'report.json',evidence)
                product.rename(dest)
        except (OSError,ValueError,RuntimeError,KeyError,subprocess.CalledProcessError) as exc:
            evidence.update(status='stopped',error=str(exc),finished=core.utc())
            core.atomic_json(logdir/'failure.json',evidence)
            raise
        print(json.dumps(evidence['chr22'],indent=2))
        print('PASS: chr22 candidate decoy shard saved with decoys.fa.gz, intervals.tsv and checksums in report.json.')


if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,RuntimeError,KeyError,subprocess.CalledProcessError) as exc:
        raise SystemExit(f'Decoy shard stopped: {exc}')
