#!/usr/bin/env python3
"""Paired, reference-only 50-base challenge. No study FASTQs or production indexes."""
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import random
import re
import subprocess
import tempfile
import time

import audit_chr22 as audit
import compare_chr22 as compare
import decoy_shard as shard
import index_pilot as pilot
from prepare_reference import core, preflight, require

READ = 50
N = 4096
SEED = 104526
ARMS = ('baseline','mashmap','minimap','union')
STRATA = ('outside','mash_only','mini_only','shared')
CODES = ('t','d','u')


def rc(s):
    return s.translate(audit.COMPLEMENT)[::-1]


def canonical(s):
    return min(s,rc(s))


def intervals(bases, spans):
    """Split at masked positions before deriving candidate membership."""
    last = -1
    for a,b in spans:
        require(last<a<b<=len(bases),'Invalid source spans')
        last=b
        for match in shard.ACGT.finditer(bases,a,b):
            if match.end()-match.start()>=pilot.K:
                yield match.span()


def membership(bases, first, second):
    labels = bytearray(len(bases))
    for a,b in first:
        labels[a:b] = b'1'*(b-a)
    for a,b in second:
        labels[a:b] = labels[a:b].translate(bytes.maketrans(b'\x001',b'23'))
    for m in re.finditer(rb'[^ACGT]+',bases):
        labels[m.start():m.end()] = b'x'*(m.end()-m.start())
    combined = [m.span() for m in re.finditer(b'[123]+',labels)]
    return labels, combined


def positions(ranges, limit, rng):
    """Draw uniformly over possible starts without materializing every window."""
    eligible = [(a,b-READ+1) for a,b in ranges if b-a>=READ]
    total = sum(b-a for a,b in eligible)
    ranks = iter(sorted(rng.sample(range(total),min(limit,total))))
    index = next(ranks,None)
    offset = 0
    chosen = []
    for a,b in eligible:
        while index is not None and index < offset + b-a:
            chosen.append(a+index-offset)
            index = next(ranks,None)
        offset += b-a
    return total, chosen


def present(words, sequences):
    # The lookups include both orientations. A masked base can never match a valid word.
    wanted = words | {rc(s) for s in words}
    hits = set()
    for seq in sequences:
        for i in range(len(seq)-READ+1):
            s = seq[i:i+READ]
            if s in wanted:
                hits.add(s)
    return {canonical(s) for s in hits}


def panel(bases, labels, queries, limit=N):
    rng = random.Random(SEED)
    origins = []
    available = {}
    for code,group in enumerate(STRATA):
        pattern = (bytes([code+48]) if code else b'\0') + b'+'
        ranges = (m.span() for m in re.finditer(pattern,labels))
        available[group], starts = positions(ranges,limit,rng)
        require(starts,f'No valid 50-base windows for {group}')
        origins.extend((group,'chr22',i,bases[i:i+READ]) for i in starts)
    for name,seq in queries:
        runs = (m.span() for m in shard.ACGT.finditer(seq))
        _,starts = positions(runs,1,rng)
        if starts:
            i=starts[0]
            origins.append(('transcript',name,i,seq[i:i+READ]))
    require(any(g=='transcript' for g,_,_,_ in origins),'No transcript controls')
    print('Checking source ambiguity against both strands of the pilot targets and masked chr22',flush=True)
    genomic = {canonical(s) for g,_,_,s in origins if g!='transcript'}
    transcribed = {canonical(s) for g,_,_,s in origins if g=='transcript'}
    ambiguous = present(genomic,(s for _,s in queries)) | present(transcribed,[bases])
    reads = []
    truth = hashlib.sha256()
    for group,source,start,template in origins:
        shared = canonical(template) in ambiguous
        reverse = rng.randrange(2)
        original = rc(template) if reverse else template
        pos = rng.randrange(READ)
        change = rng.choice(b'ACGT'.replace(original[pos:pos+1],b''))
        altered = original[:pos]+bytes([change])+original[pos+1:]
        truth.update(f'{group}\t{source}\t{start}\t{reverse}\t{pos}\t{change}\t{shared}\n'.encode())
        for error,seq in [('clean',original),('one_sub',altered)]:
            reads.append((f'{group}/{error}/'+('ambiguous' if shared else 'distinct'),seq))
    rng.shuffle(reads)
    return reads,dict(seed=SEED,available_genomic_starts=available,templates=len(origins),
                      transcripts_skipped=len(queries)-sum(g=='transcript' for g,_,_,_ in origins),
                      origin_sha256=truth.hexdigest())


def write_reads(path,reads):
    with path.open('wb') as out:
        for i,(_,seq) in enumerate(reads):
            require(len(seq)==READ and shard.ACGT.fullmatch(seq),'Invalid test read')
            out.write(f'@r{i}\n'.encode()+seq+b'\n+\n'+b'I'*READ+b'\n')


def outcomes(path,meta,n):
    """Only infer mapped names after reconciling all three totals."""
    flags = ['t']*n
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            fields=line.split()
            require(len(fields)==2 and re.fullmatch(r'r[0-9]+',fields[0])
                    and fields[1] in ('d','u'),'Unexpected single-end status: '+line[:80])
            index=int(fields[0][1:])
            require(index<n and flags[index]=='t','Unknown or repeated read ID')
            flags[index]=fields[1]
    require(meta['num_processed']==n and flags.count('t')==meta['num_mapped']
            and flags.count('d')==meta['num_decoy_fragments'],
            f'Unreconciled read status: {dict(Counter(flags))}, processed={meta["num_processed"]}, '
            f'mapped={meta["num_mapped"]}, decoys={meta["num_decoy_fragments"]}')
    return flags


def summarize(reads, results):
    """Store paired transitions so comparisons use identical reads and denominators."""
    require(set(results)==set(ARMS) and all(len(results[a])==len(reads) for a in ARMS),
            'Missing or truncated comparison')
    paired = defaultdict(Counter)
    for i,(group,_) in enumerate(reads):
        key=''.join(results[a][i] for a in ARMS)
        require(all(c in CODES for c in key),'Unexpected status')
        paired[group][key]+=1
    return {g:dict(sorted(counts.items())) for g,counts in sorted(paired.items())}


def display(paired):
    print('Distinct source templates only. Counts mapping to any transcript.')
    print('Group                 Reads  Baseline   MashMap  minimap2    Union')
    for group,counts in paired.items():
        if not group.endswith('/distinct'):
            continue
        mapped = [sum(n for key,n in counts.items() if key[i]=='t') for i in range(len(ARMS))]
        print(f'{group[:-9]:21} {sum(counts.values()):5}',*(f'{n:8}' for n in mapped))
    print('For transcript controls, higher retention is preferable. For genomic reads, lower is preferable.')


def regenerate(folder,entry,queries,bases,evidence, *, memory_gib=8):
    ref = json.loads((pilot.META/'chr22_minimap2.json').read_text())
    require(ref['checkpoint']==entry['sha256'] and ref['args']==compare.ARGS
            and ref['image']==compare.IMAGE and ref['salmon']==pilot.IMAGES['salmon'],
            'Pilot recipe changed')
    pilot.write_fasta(folder/'masked.fa',[('chr22',bases.decode())])
    pilot.write_fasta(folder/'query.fa',((n,s.decode()) for n,s in queries))
    for name,key in [('masked.fa','masked_sha256'),('query.fa','query_sha256')]:
        require(core.hash_file(folder/name,'sha256')==entry['key'][key],'Pilot input changed')
    compare.execute(folder,'chr22_repeat',evidence,memory_gib=memory_gib)
    repeat=evidence['steps']['chr22_repeat']
    require(repeat['input_queries']==len(queries) and repeat['version']==ref['steps']['chr22_batch01']['version'],
            'Unexpected input count or mapper version')
    stats,spans=compare.inspect(folder/'hits.paf','chr22',bases,dict(queries))
    prior=bytearray(len(bases))
    for a,b in entry['spans']:
        prior[a:b]=b'\x01'*(b-a)
    stats['seeded_bases_in_previous_spans']=sum(prior.count(1,a,b) for a,b in spans)
    require(stats==ref['comparison'],f'First-batch minimap2 metrics changed: {stats}')
    evidence['regenerated']=stats
    return spans


def decoy_name(a,b):
    return f'decoy_chr22_{a}_{b}'


def run_arm(folder, arm, queries, bases, spans, reads, evidence):
    print(f'{arm}: {len(queries):,} transcript targets and {len(spans):,} candidate intervals',flush=True)
    ids = {n for n,_ in queries}
    names = [decoy_name(a,b) for a,b in spans]
    def records():
        for name,seq in queries:
            yield name,seq.decode()
        for name,(a,b) in zip(names,spans):
            yield name,bases[a:b].decode()
    pilot.write_fasta(folder/'combined.fa',records())
    args=['index','-t','combined.fa','-i','idx','-p','2','-k',str(pilot.K),'--keepDuplicates']
    if names:
        (folder/'decoys.txt').write_text('\n'.join(names)+'\n',encoding='ascii')
        args.extend(['--decoys','decoys.txt'])
    pilot.run(folder,arm+'_index','salmon',args,evidence)
    write_reads(folder/'panel.fq',reads)
    require(core.hash_file(folder/'panel.fq','sha256')==evidence['panel_sha256'],'Test panel changed')
    cmd=['quant','-i','idx','-l','U','-r','panel.fq','-o','out','-p','2','--fldMean','150',
         '--fldSD','20','--validateMappings','--writeUnmappedNames']
    pilot.run(folder,arm+'_quant','salmon',cmd,evidence)
    aux=folder/'out/aux_info'
    meta=json.loads((aux/'meta_info.json').read_text())
    with (folder/'out/quant.sf').open() as f:
        actual=[r['Name'] for r in csv.DictReader(f,delimiter='\t')]
    require(len(actual)==len(ids)==len(queries) and set(actual)==ids,
            f'{arm}: quantification target IDs changed')
    require((0<meta['num_decoy_targets']<=len(names)) if names else meta['num_decoy_targets']==0,
            'Invalid indexed decoy count')
    flags=outcomes(aux/'unmapped_names.txt',meta,len(reads))
    evidence['arms'][arm]=dict(input_decoys=len(names),indexed_decoys=meta['num_decoy_targets'],
                               bases=sum(b-a for a,b in spans),totals=dict(Counter(flags)),
                               fasta_sha256=core.hash_file(folder/'combined.fa','sha256'))
    print(f'{arm}: {dict(Counter(flags))}',flush=True)
    return flags


def main():
    import fcntl
    base=pilot.REF/'compact_decoy_v2'
    require(base.resolve()==base and base.is_dir(),'Expected verified first batch')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        preflight(base,Path('/mnt/c'))
        shard.check_pilot()
        for image in (compare.IMAGE,pilot.IMAGES['salmon']['image']):
            subprocess.run(['docker','image','inspect',image],stdout=subprocess.DEVNULL,check=True)
        entry, queries, masked = audit.verified_inputs()
        bases = bytes(masked)
        del masked
        evidence=dict(status='reference_challenge_only',revision=subprocess.check_output(
            ['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip(),checkpoint=entry['sha256'],
            salmon=pilot.IMAGES['salmon'],minimap2=compare.IMAGE,steps={},arms={},arm_order=list(ARMS))
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            second=regenerate(Path(tmp),entry,queries,bases,evidence)
        a=list(intervals(bases,entry['spans']))
        b=list(intervals(bases,second))
        old=json.loads((pilot.META/'chr22_overlap.json').read_text())
        require(len(a)==old['usable_parts'] and sum(y-x for x,y in a)==old['usable_bases'],
                'MashMap interval extraction changed')
        labels,combined=membership(bases,a,b)
        reads,design=panel(bases,labels,queries)
        del labels
        evidence['design']=design
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            path=Path(tmp)/'panel.fq'
            write_reads(path,reads)
            evidence['panel_sha256']=core.hash_file(path,'sha256')
        results={}
        for arm,spans in zip(ARMS,[[],a,b,combined],strict=True):
            with tempfile.TemporaryDirectory(dir=base) as tmp:
                results[arm]=run_arm(Path(tmp),arm,queries,bases,spans,reads,evidence)
        evidence['paired_counts']=summarize(reads,results)
        destination=core.ROOT.parent/'work/decoy_validation'
        destination.mkdir(parents=True,exist_ok=True)
        require(destination.resolve()==destination,'Unexpected output directory')
        path=destination/('challenge-'+str(time.time_ns())+'.json')
        core.atomic_json(path,evidence)
        display(evidence['paired_counts'])
        print(f'Report: {path}')
        print('PASS: four temporary pilot references compared. No study reads or production index.')


if __name__=='__main__':
    main()
