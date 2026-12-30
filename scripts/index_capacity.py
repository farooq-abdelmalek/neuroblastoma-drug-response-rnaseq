#!/usr/bin/env python3
"""Measure full target capacity with the limited chr22 decoys. Temporary outputs only."""
import csv
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

import challenge_results as results
import validate_decoys as v
from prepare_reference import core, require, GIB

pilot = v.pilot
HOST = Path('/mnt/c')
SCRATCH = 14*GIB
BUDGET = 1200


def space(folder):
    return min(shutil.disk_usage(d).free for d in (folder,HOST))


def size(folder):
    used=0
    for path in folder.rglob('*'):
        try:
            if path.is_file() and not path.is_symlink():
                used+=path.stat().st_size
        except FileNotFoundError:
            continue  # Salmon removes intermediate files during indexing.
    return used


def prepare(work, report):
    prior = results.load('chr22_challenge')
    results.verify(prior)
    entry,queries,bases = v.audit.verified_inputs()
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        second = v.regenerate(Path(tmp),entry,queries,bases,report)
    first = list(v.intervals(bases,entry['spans']))
    _,both = v.membership(bases,first,list(v.intervals(bases,second)))
    decoys = [(f'decoy_chr22_{a}_{b}',bases[a:b].decode()) for a,b in both]
    check = work/'check.fa'
    pilot.write_fasta(check,[(n,s.decode()) for n,s in queries]+decoys)
    digest = core.hash_file(check,'sha256')
    require(digest==prior['arms']['union']['fasta_sha256'],'Combined pilot sequences changed')
    check.unlink()
    pilot.write_fasta(work/'decoys.fa',decoys)
    (work/'decoys.txt').write_text(''.join(n+'\n' for n,_ in decoys),encoding='ascii')
    with gzip.open(v.shard.SOURCE,'rb') as src, (work/'combined.fa').open('wb') as out:
        shutil.copyfileobj(src,out,1024*1024)
        with (work/'decoys.fa').open('rb') as extra:
            shutil.copyfileobj(extra,out)
    reads = [('synthetic',s[200:250]) for _,s in queries if v.shard.ACGT.fullmatch(s[200:250])]
    require(len(reads)>=10000,'Too few synthetic load probes')
    v.write_reads(work/'probe.fq',reads)
    report.update(pilot_fasta_sha256=digest,combined_sha256=core.hash_file(work/'combined.fa','sha256'),
                  decoys=len(both),probe_reads=len(reads),probe_sha256=core.hash_file(work/'probe.fq','sha256'))


def create_command(work,args,readonly=(),*,benchmark_threads=None):
    mounts=[]
    for source,target in readonly:
        require(source.is_absolute() and source.resolve(strict=True)==source and ',' not in str(source)
                and re.fullmatch(r'/inputs/[A-Za-z0-9._-]+',target) and target.rsplit('/',1)[1] not in ('.','..'),
                'Unsafe input mount')
        mounts.extend(['--mount',f'type=bind,src={source},dst={target},readonly'])
    setup = pilot.SALMON_RUNTIME.read_text(encoding='ascii')
    shell = (setup+'\nstatus=0\n"$@" || status=$?\n'
             'if test -r /sys/fs/cgroup/memory.peak; then echo PEAK=$(cat /sys/fs/cgroup/memory.peak); fi\n')
    if benchmark_threads is not None:
        require(benchmark_threads in (4,8) and args[0]=='quant' and args.count('-p')==1
                and args[args.index('-p')+1]==str(benchmark_threads), 'Mismatched benchmark threads')
        shell += 'cat /sys/fs/cgroup/cpu.stat\n'
    shell += 'exit "$status"'
    return ['docker','create','--pull=never','--network','none',f'--cpus={benchmark_threads or 4}','--memory=8g',
            '--memory-swap=8g','--user',f'{os.getuid()}:{os.getgid()}','-e','HOME=/tmp',
            *mounts,'-v',f'{work}:/pilot','-w','/pilot',pilot.IMAGES['salmon']['image'],
            'sh','-ec',shell,'runner','salmon',*args]


def bounded(work,step,args,report,deadline,*,readonly=(),scratch=SCRATCH,benchmark_threads=None):
    require(space(work)>32*GIB and time.monotonic()<deadline,'Insufficient remaining budget')
    cmd=create_command(work,args,readonly,benchmark_threads=benchmark_threads)
    cid=subprocess.check_output(cmd,text=True,timeout=45).strip()
    require(re.fullmatch('[a-f0-9]{64}',cid),'Unexpected container ID')
    record=dict(command=['salmon',*args],max_observed_scratch=0)
    report['steps'][step]=record
    log=work/(step+'.log')
    start=time.monotonic()
    child=None
    print(f'{step}: up to {benchmark_threads or 4} CPUs and 8 GiB. {max(0,deadline-start):.0f} seconds left.',flush=True)
    try:
        with log.open('wb') as stream:
            child=subprocess.Popen(['docker','start','-a',cid],stdout=stream,stderr=subprocess.STDOUT)
            last=start
            while child.poll() is None:
                now=time.monotonic()
                used=size(work)
                record['max_observed_scratch']=max(record['max_observed_scratch'],used)
                if now>=deadline or used>=scratch or space(work)<=32*GIB:
                    record['stop']='time' if now>=deadline else 'space'
                    subprocess.run(['docker','stop','--time','5',cid],check=True,timeout=30)
                    child.wait(timeout=30)
                    break
                if now-last>=60:
                    print(f'{step}: {now-start:.0f} s, {used/GIB:.2f} GiB temporary files',flush=True)
                    last=now
                try:
                    child.wait(timeout=3)
                except subprocess.TimeoutExpired:
                    pass
        state=json.loads(subprocess.check_output(
            ['docker','inspect','--format','{{json .State}}',cid],text=True,timeout=30))
        with log.open('rb') as f:
            f.seek(max(0,log.stat().st_size-3000))
            tail=f.read().decode(errors='replace')
        peak=re.search(r'PEAK=(\d+)',tail)
        record.update(seconds=round(time.monotonic()-start,2),exit_code=state['ExitCode'],
                      oom_killed=state['OOMKilled'],peak_bytes=int(peak[1]) if peak else None,
                      max_observed_scratch=max(record['max_observed_scratch'],size(work)))
        if benchmark_threads is not None:
            usage=re.search(r'(?m)^usage_usec (\d+)',tail)
            record.update(cpu_quota=benchmark_threads, cpu_usec=int(usage[1]) if usage else None)
        print(json.dumps(record),flush=True)
        if ('stop' in record or child.returncode or state['ExitCode'] or
                state['Status']!='exited' or state['OOMKilled']):
            raise RuntimeError(f'{step} stopped. Last log lines:\n{tail}')
    finally:
        # Only the disposable container created by this invocation is removed.
        subprocess.run(['docker','rm','-f',cid],stdout=subprocess.DEVNULL,timeout=35,check=True)
        if child is not None and child.poll() is None:
            child.wait(timeout=30)


def reconcile(folder, lengths, report):
    meta=json.loads((folder/'aux_info/meta_info.json').read_text())
    require(meta['num_processed']==report['probe_reads'] and meta['num_mapped']>0,
            'Synthetic load probe did not quantify')
    require(0<meta['num_decoy_targets']<=report['decoys'],'Unexpected decoy count')
    seen=set()
    with (folder/'quant.sf').open() as f:
        for row in csv.DictReader(f,delimiter='\t'):
            name=row['Name']
            require(name in lengths and name not in seen,'Unexpected or duplicated transcript ID')
            seen.add(name)
    missing=sorted(lengths.keys()-seen)
    report['targets']=dict(expected=len(lengths),reported=len(seen),missing_count=len(missing),
                           first_missing=[[n,lengths[n]] for n in missing[:50]],
                           under_k=sum(n<pilot.K for n in lengths.values()),
                           mapped_probes=meta['num_mapped'],indexed_decoys=meta['num_decoy_targets'])
    require(all(lengths[n]<pilot.K for n in missing),'Missing targets at or above k. See targets.first_missing in the capacity report for up to 50 missing IDs and lengths.')


def main():
    import fcntl
    base=pilot.REF/'compact_decoy_v2'
    require(base.resolve()==base and base.is_dir(),'Expected verified first batch')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        v.preflight(base,HOST)
        require(space(base)>=46*GIB,'Capacity test needs at least 46 GiB free')
        v.shard.check_pilot()
        for image in (v.compare.IMAGE,pilot.IMAGES['salmon']['image']):
            subprocess.run(['docker','image','inspect',image],stdout=subprocess.DEVNULL,check=True)
        report=dict(status='stopped',revision=subprocess.check_output(
            ['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip(),steps={},
            salmon=pilot.IMAGES['salmon'],minimap2=v.compare.IMAGE,started=core.utc(),
            runtime_sha256=core.hash_file(pilot.SALMON_RUNTIME,'sha256'))
        dest=core.ROOT.parent/'work/index_capacity'
        dest.mkdir(exist_ok=True,parents=True)
        require(dest.resolve()==dest,'Unexpected report directory')
        path=dest/f'capacity-{time.time_ns()}.json'
        try:
            with tempfile.TemporaryDirectory(dir=base) as tmp:
                work=Path(tmp)
                print('Preparing complete primary transcript list with only the pilot chr22 decoys',flush=True)
                prepare(work,report)
                deadline=time.monotonic()+BUDGET
                bounded(work,'index',['index','-t','combined.fa','-i','idx','-p','4','-k',str(pilot.K),
                        '--keepDuplicates','--decoys','decoys.txt'],report,deadline)
                report['index_bytes']=size(work/'idx')
                require(report['index_bytes']>0,'Missing index')
                bounded(work,'load',['quant','-i','idx','-l','U','-r','probe.fq','-o','out','-p','4',
                        '--fldMean','150','--fldSD','20','--validateMappings'],report,deadline)
                lengths=v.shard.query_lengths(pilot.REF/'primary/tx2gene.tsv')
                require(len(lengths)==646577,'Target count changed')
                reconcile(work/'out',lengths,report)
            report['status']='capacity_only'
            print(json.dumps(report['targets']),flush=True)
            print('PASS: capacity check only. Temporary index removed. No study reads used.')
        except Exception as exc:
            report['error']=str(exc)
            raise
        finally:
            report['finished']=core.utc()
            core.atomic_json(path,report)
            print(f'Report: {path}',flush=True)


if __name__=='__main__':
    main()
