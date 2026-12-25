#!/usr/bin/env python3
"""Build the chr22 compact-decoy shard against the entire verified transcriptome."""
import csv
import gzip
import json
import math
import os
from pathlib import Path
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
              k=pilot.K, threads=4, memory_gib=8, search_budget_seconds=1200)
MATCH = re.compile(b'\x01+')
ACGT = re.compile(rb'[ACGT]+')


def query_lengths(path):
    sizes = {}
    with path.open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            name, size = row['transcript_id'], int(row['length'])
            require(name not in sizes and size>0,'Invalid transcript count or length')
            sizes[name]=size
    require(sizes,'Empty query set')
    return sizes


def legacy_regions(path, target, size, queries):
    """Translate MashMap 2 zero-based inclusive target endpoints to half-open spans."""
    covered = bytearray(size)
    hits = 0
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


def map2(folder, step, evidence, *, source=None, logdir=None):
    name=f'ngp-decoy-{os.getpid()}-{time.time_ns()}'
    cmd=map_command(folder,source,name=name)
    log=(logdir if logdir else folder)/(step+'.log')
    print(f'{step}: MashMap 2 (up to 8 GiB, 4 CPUs, 20-minute budget)',flush=True)
    start=time.monotonic()
    expired=False
    with log.open('wb') as out:
        child=subprocess.Popen(cmd,stdout=out,stderr=subprocess.STDOUT)
        try:
            while True:
                remaining=RECIPE['search_budget_seconds']-(time.monotonic()-start)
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
        f.seek(max(0,log.stat().st_size-5000))
        tail=f.read().decode(errors='replace')
    peak=re.search(r'PEAK=(\d+)',tail)
    record=dict(command=cmd[cmd.index('mashmap'):],seconds=round(time.monotonic()-start,2),
                peak_bytes=int(peak[1]) if peak else None,exit_code=child.returncode,
                time_budget_exceeded=expired)
    evidence['steps'][step]=record
    if expired or child.returncode:
        raise RuntimeError(f'{step}: exit {child.returncode} after {record["seconds"]} s; budget exceeded={expired}. Log: {log}\n{tail}')
    print(json.dumps(record),flush=True)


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
                pilot.synthetic(synthetic,evidence,aligner=lambda folder,step,ev:map2(folder,step,ev,logdir=logdir),
                    region_parser=lambda path,target,size,tx:legacy_regions(path,target,size,{k:len(v) for k,v in tx.items()}))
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
                map2(work,'chr22_all_queries',evidence,source=SOURCE,logdir=logdir)
                hits,spans=legacy_regions(work/'hits.paf','chr22',len(bases),elig)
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
        print(json.dumps(evidence,indent=2))
        print('PASS: chr22 candidate decoy shard. No human index or sample quantification yet.')


if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,RuntimeError,KeyError,subprocess.CalledProcessError) as exc:
        raise SystemExit(f'Decoy shard stopped: {exc}')
