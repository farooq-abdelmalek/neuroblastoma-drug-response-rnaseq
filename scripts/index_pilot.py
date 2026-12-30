#!/usr/bin/env python3
"""Phase 6B calibration. Synthetic reads and chromosome 22 reference only."""
import csv
import gzip
import json
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile
import time

from prepare_reference import core, GTF, GENOME, require, fasta, preflight

META = core.ROOT / 'metadata/reference'
IMAGES = json.loads((META/'pilot_images.json').read_text())
REF = core.ROOT.parent / 'references/gencode_v50'
K = 23
SALMON_RUNTIME = Path(__file__).with_name('salmon_runtime.sh')


def verify_reference(root):
    expected = json.loads((META/'primary_report.json').read_text())
    require(json.loads((root/'primary/report.json').read_text()) == expected, 'Unexpected reference report')
    for folder, hashes in [(root, {k:v['sha256'] for k,v in expected['inputs'].items()}),
                           (root/'primary', expected['products'])]:
        for name, digest in hashes.items():
            path = folder / name
            require(path.is_file() and not path.is_symlink() and core.hash_file(path,'sha256') == digest,
                    f'Reference changed: {name}')
    print('PASS: reference inputs and products match Phase 6A', flush=True)


def container_command(folder, tool, args):
    image = IMAGES[tool]['image']
    setup = SALMON_RUNTIME.read_text(encoding='ascii') if tool=='salmon' else ''
    return ['docker','run','--rm','--pull=never','--network','none','--cpus=2',
           '--memory=4g','--memory-swap=4g','--user',f'{os.getuid()}:{os.getgid()}',
           '-e','HOME=/tmp','-v',f'{folder}:/pilot','-w','/pilot',image,'sh','-ec',
           setup+'\n"$@"\nif test -r /sys/fs/cgroup/memory.peak; then echo PEAK=$(cat /sys/fs/cgroup/memory.peak); fi',
           'runner',tool,*args]


def run(folder, step, tool, args, evidence):
    """Run one network-isolated tool in a disposable directory. Record cgroup peak if available."""
    cmd = container_command(folder,tool,args)
    print(step, flush=True)
    start = time.monotonic()
    log = folder / (step+'.log')
    with log.open('wb') as out:
        result = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT)
    with log.open('rb') as stream:
        stream.seek(max(0,log.stat().st_size-6000))
        tail = stream.read().decode(errors='replace')
    if result.returncode:
        raise RuntimeError(f'{step} failed ({result.returncode})\n{tail}')
    peak = re.search(r'PEAK=(\d+)',tail)
    usage = dict(command=[tool,*args], seconds=round(time.monotonic()-start,2),
                 peak_bytes=int(peak[1]) if peak else None)
    if tool=='salmon':
        usage['runtime_sha256'] = core.hash_file(SALMON_RUNTIME,'sha256')
    evidence['steps'][step] = usage
    print(f"{step}: {usage['seconds']} s, memory peak in bytes {usage['peak_bytes']}",flush=True)
    return tail


def write_fasta(path, records):
    with path.open('w',encoding='ascii',newline='') as out:
        for name, seq in records:
            out.write(f'>{name}\n')
            for i in range(0,len(seq),80):
                out.write(seq[i:i+80]+'\n')


def align(folder, name, evidence):
    run(folder,name,'mashmap',['-r','masked.fa','-q','query.fa','-t','2','--pi','80',
                               '-s','500','-o','hits.paf'],evidence)


def regions(path, target, size, queries):
    """Validate MashMap 3 PAF target coordinates and merge overlapping intervals."""
    spans = []
    with path.open() as f:
        for line in f:
            a = line.split()
            require(len(a)>=12 and a[0] in queries and a[4] in ('+','-') and a[5]==target
                    and int(a[6])==size and 0<=int(a[2])<int(a[3])<=int(a[1]),'Unexpected PAF record')
            start,end = map(int,a[7:9])
            require(0<=start<end<=size,'Invalid target interval')
            spans.append((start,end))
            require(len(spans)<=500000,'Pilot mapping count exceeded')
    merged = []
    for start,end in sorted(spans):
        if merged and start<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(end,merged[-1][1]))
        else:
            merged.append((start,end))
    return len(spans),merged


def fixture():
    rng = random.Random(104526)
    def seq():
        return ''.join(rng.choices('ACGT',k=8000))
    unique,shared,similar = seq(),seq(),seq()
    decoy = list(similar)
    # One central mismatch to the transcript in each simulated decoy read.
    for i in range(24,len(decoy),50):
        decoy[i] = 'ACGT'[('ACGT'.index(decoy[i])+1)%4]
    return {'unique1':unique,'copy1':shared,'copy2':shared,'similar1':similar}, ''.join(decoy)


def validate_quant(meta, rows):
    counts = {r['Name']:float(r['NumReads']) for r in rows}
    require(len(rows)==4 and set(counts)=={'unique1','copy1','copy2','similar1'},
            'Unexpected transcript set or duplicate transcript ID lost')
    require(meta['num_processed']==16000 and meta['num_decoy_targets']==1
            and 1900<=meta['num_decoy_fragments']<=2000 and 13900<=meta['num_mapped']<=14100,
            f"Unexpected synthetic read accounting: {meta}")
    require(abs(counts['unique1']-12000)<=100 and abs(counts['copy1']+counts['copy2']-2000)<=100
            and 0<=counts['similar1']<=100,'Unexpected synthetic assignment')
    return dict(processed=meta['num_processed'],mapped=meta['num_mapped'],
                decoy_fragments=meta['num_decoy_fragments'],counts=counts)


def synthetic(folder, evidence, *, aligner=align, region_parser=regions):
    tx,genomic = fixture()
    write_fasta(folder/'query.fa',tx.items())
    write_fasta(folder/'masked.fa',[('test_region',genomic)])
    aligner(folder,'synthetic_map',evidence)
    _,spans = region_parser(folder/'hits.paf','test_region',len(genomic),tx)
    require(spans,'Synthetic genomic match not found')
    start,end = max(spans,key=lambda ab:ab[1]-ab[0])
    require(end-start>=1000,'Synthetic match unexpectedly short')
    write_fasta(folder/'combined.fa',[*tx.items(),('decoy1',genomic[start:end])])
    (folder/'decoys.txt').write_text('decoy1\n')
    run(folder,'synthetic_index','salmon',['index','-t','combined.fa','-i','idx','-p','2',
        '--decoys','decoys.txt','-k',str(K),'--keepDuplicates'],evidence)
    offsets = list(range(((start+249)//50)*50,end-249,50))
    rng = random.Random(50)
    reads = [s[j:j+50] for s,n in [(tx['unique1'],12000),(tx['copy1'],2000)]
             for j in rng.choices(range(250,7700),k=n)]
    reads.extend(genomic[i:i+50] for i in rng.choices(offsets,k=2000))
    rng.shuffle(reads)
    with (folder/'reads.fq').open('w',encoding='ascii',newline='') as f:
        for i,read in enumerate(reads):
            f.write(f'@sim{i}\n{read}\n+\n{"I"*50}\n')
    run(folder,'synthetic_quant','salmon',['quant','-i','idx','-l','U','-r','reads.fq','-o','out',
        '-p','2','--fldMean','150','--fldSD','20','--validateMappings'],evidence)
    meta = json.loads((folder/'out/aux_info/meta_info.json').read_text())
    with (folder/'out/quant.sf').open() as f:
        rows = list(csv.DictReader(f,delimiter='\t'))
    evidence['synthetic'] = validate_quant(meta,rows)
    print('PASS: simulated reads, duplicate IDs and decoy rejection',flush=True)


def chromosome(path, chrom):
    bases = bytearray()
    active = False
    with gzip.open(path,'rb') as genome:
        for line in genome:
            if line.startswith(b'>'):
                if active:
                    break
                active = line[1:].split()[0].decode()==chrom
            elif active:
                bases.extend(line.strip().upper())
    require(bases, f'Missing {chrom}')
    return bases


def mask(bases, gtf, chrom):
    ids = set()
    prefix = (chrom+'\t').encode()
    with gzip.open(gtf,'rb') as f:
        for line in f:
            if not line.startswith(prefix):
                continue
            a = line.split(b'\t')
            if a[2] == b'exon':
                # GTF is one-based and closed. Python slices are zero-based, end exclusive.
                left,right = int(a[3])-1,int(a[4])
                require(0<=left<right<=len(bases),'Exon outside chromosome')
                bases[left:right] = b'N'*(right-left)
            elif a[2] == b'transcript':
                match = re.search(rb'\btranscript_id "([^"]+)"',a[8])
                require(match,'Missing transcript ID')
                ids.add(match[1].decode())
    require(ids,'No transcript models')
    return ids


def calibrate(folder, evidence):
    print('Masking exons on chromosome 22 for reference-only calibration',flush=True)
    bases = chromosome(REF/GENOME,'chr22')
    before = bases.count(b'N')
    ids = mask(bases,REF/GTF,'chr22')
    masked = bases.count(b'N')-before
    require(masked>0,'Missing exon mask')
    write_fasta(folder/'masked.fa',[('chr22',bases.decode())])
    queries = {}
    found = set()
    for header,seq in fasta(REF/'primary/primary.fa.gz'):
        if header[0] in ids:
            found.add(header[0])
            if len(seq)>=500:
                queries[header[0]]=seq
    require(found==ids and queries,'Incomplete chr22 transcript selection')
    require((len(bases),masked,len(ids),len(queries),sum(map(len,queries.values()))) ==
            (50818468,4486302,15002,13695,32052304), 'chr22 differs from verified release 50 calibration inputs')
    print(f'PASS: chr22 exon mask, {len(queries):,} eligible transcript queries',flush=True)
    write_fasta(folder/'query.fa',queries.items())
    align(folder,'chr22_map',evidence)
    hits,spans = regions(folder/'hits.paf','chr22',len(bases),queries)
    evidence['chr22'] = dict(bases=len(bases),newly_masked=masked,models=len(ids),
        queries=len(queries),query_bases=sum(map(len,queries.values())),paf_records=hits,
        merged_regions=len(spans),span_bases=sum(b-a for a,b in spans),
        non_N_bases=sum(b-a-bases.count(b'N',a,b) for a,b in spans))
    require(evidence['chr22']['non_N_bases']>0,'No usable chr22 match. Review MashMap output.')


def main():
    import fcntl
    base = core.ROOT.parent/'work/index_pilot'
    base.mkdir(exist_ok=True,parents=True)
    require(base.resolve()==base,'Unexpected pilot path')
    with (base/'pilot.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        preflight(base,Path('/mnt/c'))
        verify_reference(REF)
        evidence = dict(revision=subprocess.check_output(['git','rev-parse','HEAD'],
            cwd=core.ROOT,text=True).strip(),images=IMAGES,steps={},versions={},started=core.utc())
        subprocess.run(['docker','info','--format','{{.ServerVersion}}'],check=True)
        for tool,info in IMAGES.items():
            image = info['image']
            require(re.fullmatch('quay.io/biocontainers/'+tool+'@sha256:[0-9a-f]{64}',image),'Digest missing')
            if subprocess.run(['docker','image','inspect',image],stdout=subprocess.DEVNULL,
                              stderr=subprocess.DEVNULL).returncode:
                subprocess.run(['docker','pull',image],check=True)
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            root = Path(tmp)
            for tool in IMAGES:
                tail = run(root,tool+'_version',tool,['--version'],evidence)
                version = tail.split('PEAK=')[0].strip()
                print(version,flush=True)
                require(IMAGES[tool]['tag'].split('--')[0] in version,'Review unexpected '+tool+' version')
                evidence['versions'][tool]=version
                if tool=='salmon':
                    print('PASS: Salmon container locale probe (en_US.UTF-8 via C.utf8)',flush=True)
            for step in (synthetic,calibrate):
                folder = root/step.__name__
                folder.mkdir()
                step(folder,evidence)
        evidence['finished']=core.utc()
        evidence['status']='pilot_only'
        core.atomic_json(base/'pilot.json',evidence)
        print(json.dumps({k:evidence[k] for k in ('synthetic','chr22')},indent=2))
        print('PASS: synthetic controls and chromosome 22 calibration completed. No study reads used.')


if __name__=='__main__':
    try:
        main()
    except (OSError,ValueError,RuntimeError,KeyError,subprocess.CalledProcessError) as exc:
        raise SystemExit(f'Index pilot stopped: {exc}')
