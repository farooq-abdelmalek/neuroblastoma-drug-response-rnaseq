#!/usr/bin/env python3
"""Compare chromosome 22 reference alignments without publishing an index or modifying saved checkpoints."""
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time

import audit_chr22 as audit
import decoy_shard as shard
import index_pilot as pilot
from prepare_reference import core, preflight, require

IMAGE = (pilot.META/'minimap2.image').read_text().strip()
ARGS = ['-x','asm20','-t','4','-K','20M','-N','10','-c','--eqx',
        '-o','hits.paf','masked.fa','query.fa']
OPS = re.compile(r'([1-9][0-9]*)([=XID])')


def replay(query, target, cigar):
    """Check the alignment against oriented ACGT strings, including indels."""
    i = j = pos = matches = columns = longest = run = 0
    for m in OPS.finditer(cigar):
        require(pos == m.start(), 'Unrecognized alignment operation')
        pos = m.end()
        n, op = int(m[1]), m[2]
        columns += n
        if op == '=':
            require(query[i:i+n] == target[j:j+n], 'Incorrect match in alignment')
            matches += n
            run += n
            longest = max(longest, run)
        else:
            run = 0
            if op == 'X':
                require(all(x != y for x,y in zip(query[i:i+n],target[j:j+n])),
                        'Incorrect mismatch in alignment')
        if op != 'D':
            i += n
        if op != 'I':
            j += n
    require(pos == len(cigar) and columns and i == len(query) and j == len(target),
            'Alignment lengths disagree')
    return matches, columns, longest


def inspect(path, target, bases, queries, synthetic=False, *, minimum_span=500, offsets=None):
    """PAF intervals are zero-based, end-exclusive. Count unique query IDs."""
    raw, aligned, seed, full = set(), set(), set(), set()
    coverage = bytearray(len(bases))
    records = masked = passed = 0
    with path.open(encoding='ascii') as f:
        for line in f:
            a = line.rstrip().split('\t')
            require(len(a)>=13 and a[0] in queries and a[4] in ('+','-') and
                    (a[5] in offsets if offsets else a[5]==target),
                    'Unexpected PAF identifiers')
            name = a[0]
            qlen,qs,qe = map(int,a[1:4])
            tlen,ts,te = map(int,a[6:9])
            offset,size=offsets[a[5]] if offsets else (0,len(bases))
            require(qlen==len(queries[name]) and tlen==size and 0<=offset<=len(bases)-size
                    and 0<=qs<qe<=qlen and 0<=ts<te<=tlen,'PAF coordinates disagree')
            ts+=offset
            te+=offset
            cg = [s[5:] for s in a[12:] if s.startswith('cg:Z:')]
            require(len(cg)==1,'Expected one CIGAR')
            records += 1
            raw.add(name)
            q, t = queries[name][qs:qe], bases[ts:te]
            if not (shard.ACGT.fullmatch(q) and shard.ACGT.fullmatch(t)):
                masked += 1
                continue
            if a[4]=='-':
                q = q.translate(audit.COMPLEMENT)[::-1]
            score, length, longest = replay(q,t,cg[0])
            require((score,length)==(int(a[9]),int(a[10])), 'PAF score disagrees with alignment')
            if min(len(q),len(t))<minimum_span or score*100<80*length:
                continue
            if synthetic:
                require(name=='similar1' and a[4]=='+','Unexpected synthetic alignment')
            passed += 1
            aligned.add(name)
            if longest >= 50:
                full.add(name)
            if longest >= pilot.K:
                seed.add(name)
                coverage[ts:te] = b'\x01'*(te-ts)
    spans = [m.span() for m in shard.MATCH.finditer(coverage)]
    stats = dict(queries=len(queries),raw_records=records,raw_queries=len(raw),
                 ambiguous_records_skipped=masked,passing_records=passed,
                 passing_queries=len(aligned),aligned_exact_23=len(seed),
                 aligned_exact_50=len(full),seeded_spans=len(spans),
                 seeded_bases=sum(b-a for a,b in spans))
    return stats, spans


def execute(folder, step, evidence, budget=300, *, memory_gib=8):
    name = f'ngp-mm2-{os.getpid()}-{time.time_ns()}'
    command = ['docker','run','--rm','--name',name,'--network','none','--pull=never',
               '--cpus=4',f'--memory={memory_gib}g',f'--memory-swap={memory_gib}g','--ulimit','fsize=536870912:536870912',
               '--user',f'{os.getuid()}:{os.getgid()}','-v',f'{folder}:/pilot','-w','/pilot',
               IMAGE,'sh','-ec',
               'minimap2 --version; minimap2 "$@"; '
               'if test -r /sys/fs/cgroup/memory.peak; then echo PEAK=$(cat /sys/fs/cgroup/memory.peak); fi',
               'runner',*ARGS]
    print(f'{step}: minimap2, up to {budget} seconds',flush=True)
    start = time.monotonic()
    child = subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    try:
        log,_ = child.communicate(timeout=budget)
    finally:
        if child.poll() is None:
            subprocess.run(['docker','stop','--time','5',name],timeout=25,check=False)
            child.wait(timeout=20)
    seconds = round(time.monotonic()-start,2)
    require(child.returncode==0, f'{step} failed: {log[-1600:]}')
    version = re.search(r'(?m)^2\.28-r[0-9]+$',log)
    peak = re.search(r'PEAK=(\d+)',log)
    processed = sum(map(int,re.findall(r'mapped (\d+) sequences',log)))
    require(version and peak and processed>0, f'Incomplete mapper log: {log[-1600:]}')
    evidence['steps'][step] = dict(version=version[0],seconds=seconds,peak_bytes=int(peak[1]),
                                   input_queries=processed)
    print(json.dumps(evidence['steps'][step]),flush=True)


def main():
    import fcntl
    base = pilot.REF/'compact_decoy_v2'
    require(base.resolve()==base and base.is_dir(),'Expected the Phase 6C checkpoint directory')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        preflight(base,Path('/mnt/c'))
        shard.check_pilot()
        entry, queries, bases = audit.verified_inputs()
        require(re.fullmatch(r'quay.io/biocontainers/minimap2@sha256:[0-9a-f]{64}',IMAGE),
                'Unexpected container reference')
        subprocess.run(['docker','info','--format','{{.ServerVersion}}'],check=True)
        for image in (IMAGE,pilot.IMAGES['salmon']['image']):
            if subprocess.run(['docker','image','inspect',image],capture_output=True).returncode:
                subprocess.run(['docker','pull',image],check=True,timeout=180)
        evidence = dict(status='reference_comparison_only',image=IMAGE,args=ARGS,
                        salmon=pilot.IMAGES['salmon'],checkpoint=entry['sha256'],steps={},
                        revision=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip())
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            work = Path(tmp)
            control = work/'control'
            control.mkdir()
            def parse_control(path,target,size,tx):
                genomic = pilot.fixture()[1].encode()
                stats,spans = inspect(path,target,genomic,{n:s.encode() for n,s in tx.items()},True)
                require(stats['aligned_exact_23']==1 and stats['aligned_exact_50']==0
                        and evidence['steps']['synthetic_map']['input_queries']==len(tx),
                        'Expected a single near-match with one substitution every 50 bases')
                evidence['control_alignment'] = stats
                return stats['passing_records'],spans
            pilot.synthetic(control,evidence,aligner=execute,region_parser=parse_control)
            pilot.write_fasta(work/'masked.fa',[('chr22',bases.decode())])
            pilot.write_fasta(work/'query.fa',((n,s.decode()) for n,s in queries))
            for filename,key in [('masked.fa','masked_sha256'),('query.fa','query_sha256')]:
                require(core.hash_file(work/filename,'sha256')==entry['key'][key],
                        'Mapper inputs differ from batch 1')
            execute(work,'chr22_batch01',evidence)
            require(evidence['steps']['chr22_batch01']['input_queries']==len(queries),
                    'Incomplete query count')
            stats,spans = inspect(work/'hits.paf','chr22',bases,dict(queries))
            old = bytearray(len(bases))
            for a,b in entry['spans']:
                old[a:b] = b'\x01'*(b-a)
            stats['seeded_bases_in_previous_spans'] = sum(old.count(1,a,b) for a,b in spans)
            evidence['comparison'] = stats
        print(json.dumps(evidence,indent=2))
        print('PASS: comparison completed. No production index or study quantification.')


if __name__ == '__main__':
    main()
