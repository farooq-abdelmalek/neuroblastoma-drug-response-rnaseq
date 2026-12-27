"""Build and validate the compact Salmon reference. No study FASTQs are accessed."""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

import check_capacity
import genome_results as genome
import index_capacity as cap
from prepare_reference import core, require, GIB

pilot,v=cap.pilot,cap.v
NAME='salmon_v50_extended_k23'
INDEX=['index','-t','combined.fa','-i','idx','-p','4','-k',str(pilot.K),'--keepDuplicates',
       '--decoys','decoys.txt']
LOAD=['quant','-i','idx','-l','U','-r','probe.fq','-o','out','-p','4','--fldMean','150',
      '--fldSD','20','--validateMappings','--writeUnmappedNames']


def digest(path):
    require(path.is_file() and not path.is_symlink(),'Missing or redirected file: '+str(path))
    return core.hash_file(path,'sha256')


def inventory(folder):
    require(folder.is_dir() and not folder.is_symlink(),'Missing index directory')
    files={}
    for path in sorted(folder.rglob('*')):
        require(not path.is_symlink(),'Symlink in index')
        if path.is_file():
            files[path.relative_to(folder).as_posix()]=digest(path)
    require({'versionInfo.json','info.json','duplicate_clusters.tsv'}<=files.keys(),'Incomplete Salmon index')
    return files


def candidates(path,product):
    records={}
    name=None
    with path.open('rb') as src:
        for line in src:
            if line.startswith(b'>'):
                name=line[1:].strip().decode('ascii')
                match=re.fullmatch(r'decoy_(\S+)_(\d+)_(\d+)',name)
                require(match and name not in records,'Invalid or repeated decoy identifier')
                records[name]=bytearray()
            else:
                require(name and v.shard.ACGT.fullmatch(line.strip()),'Invalid candidate bases')
                records[name].extend(line.strip())
    for name in records:
        a,b=map(int,name.rsplit('_',2)[1:])
        seq=bytes(records[name])
        require(len(seq)==b-a and len(seq)>=50,'Decoy length mismatch')
        records[name]=seq
    require(len(records)==product['count'] and sum(map(len,records.values()))==product['bases'],
            'Unexpected number of decoys or bases')
    return records


def expected_pairs(decoys,transcripts):
    # Store only sequences present in the decoy set. All transcript IDs survive.
    owners=dict.fromkeys(decoys.values())
    for name,seq in transcripts:
        if seq in owners and owners[seq] is None:
            owners[seq]=name
    pairs={}
    for name,seq in decoys.items():
        if owners[seq] is None:
            owners[seq]=name
        else:
            pairs[name]=owners[seq]
    return pairs


def check_pairs(table,log,decoys,expected,indexed):
    observed={}
    with table.open() as src:
        rows=csv.reader(src,delimiter='\t')
        require(next(rows,None)==['RetainedRef','DuplicateRef'],'Unexpected duplicate table')
        for retained,duplicate in rows:
            if duplicate in decoys:
                require(duplicate not in observed,'Repeated duplicate record')
                observed[duplicate]=retained
    counts=[int(x.replace(',','')) for x in re.findall(
        r'There were ([0-9,]+) duplicate decoy sequences',log.read_text(errors='replace'))]
    n=len(expected)
    require(observed==expected and counts==([n] if n else []),
            f'Duplicate decoy mismatch: expected {n}, table {len(observed)}, log {counts}')
    require(indexed+n==len(decoys),'Unexplained decoy loss')


def probes(work,lengths,decoys,prior):
    queries=next(v.shard.query_batches(v.shard.SOURCE,lengths,v.shard.RECIPE['batch_size']))
    reads=[('transcript',seq[200:250].encode()) for _,seq in queries
           if v.shard.ACGT.fullmatch(seq[200:250].encode())]
    path=work/'probe.fq'
    v.write_reads(path,reads)
    require(len(reads)==prior['probe_reads'] and digest(path)==prior['probe_sha256'],
            'Capacity probe panel changed')
    n=len(reads)
    # A centered 50-mer from every tenth interval tests the decoy path as well.
    for i,seq in enumerate(decoys.values()):
        if i%10==0:
            start=(len(seq)-50)//2
            reads.append(('genome',seq[start:start+50]))
    v.write_reads(path,reads)
    return dict(transcript=n,genomic=len(reads)-n,sha256=digest(path))


def build(work,source,decoys,report):
    with (work/'decoys.txt').open('w',encoding='ascii',newline='') as stream:
        for name in decoys:
            stream.write(name+'\n')
    with gzip.open(v.shard.SOURCE,'rb') as tx,source.open('rb') as genomic, (work/'combined.fa').open('xb') as out:
        shutil.copyfileobj(tx,out,1024*1024)
        shutil.copyfileobj(genomic,out,1024*1024)
    report['combined_sha256']=digest(work/'combined.fa')
    report['decoy_names_sha256']=digest(work/'decoys.txt')
    deadline=time.monotonic()+cap.BUDGET
    cap.bounded(work,'index',INDEX,report,deadline)
    report['index_bytes']=cap.size(work/'idx')
    report['files']=inventory(work/'idx')
    report['log_sha256']=digest(work/'index.log')
    require(0<report['index_bytes']<cap.SCRATCH,'Unexpected index size')
    (work/'combined.fa').unlink()
    return deadline


def validate(work,report,lengths,decoys,pairs,output):
    cap.reconcile(output,lengths,report)
    targets=report['targets']
    require(targets['missing_count']==0,'Some transcript IDs are missing')
    check_pairs(work/'idx/duplicate_clusters.tsv',work/'index.log',decoys,pairs,targets['indexed_decoys'])
    aux=output/'aux_info'
    flags=v.outcomes(aux/'unmapped_names.txt',json.loads((aux/'meta_info.json').read_text()),report['probe_reads'])
    n=report['probes']['transcript']
    tx,genomic=Counter(flags[:n]),Counter(flags[n:])
    report['probe_outcomes']=dict(transcript=dict(tx),genomic=dict(genomic))
    require(tx['t']>0 and genomic['d']>0,'Expected both transcript matches and decoy rejections')
    require(inventory(work/'idx')==report['files'],'Index changed during load')
    print('Transcript target reconciliation:',report['targets'])
    print('Probe outcomes (t transcript, d decoy, u unmapped):',report['probe_outcomes'])


def check_saved(folder,recipe):
    require(folder.is_dir() and not folder.is_symlink(),'Invalid saved directory')
    data=json.loads((folder/'manifest.json').read_text())
    require(data['recipe']==recipe and inventory(folder/'idx')==data['files']
            and digest(folder/'index.log')==data['log_sha256']
            and digest(folder/'decoys.txt')==data['decoy_names_sha256']
            and digest(folder/'probe.fq')==data['probes']['sha256'],'Saved reference mismatch')
    return data


def run(base,pending,final,report):
    data=genome.g.load('genome_candidates')
    prior=genome.g.load('index_capacity')
    check_capacity.check(prior)
    genome.audit(data)
    v.shard.check_pilot()
    pilot.verify_reference(pilot.REF)
    folder=base/'expanded_v1'
    require(folder.resolve()==folder,'Unexpected candidate folder')
    source=genome.files(folder,data,genome.g.pilots())
    recipe=dict(reference=data['recipe']['reference'],decoys=data['product'],salmon=pilot.IMAGES['salmon'],
                runtime_sha256=digest(pilot.SALMON_RUNTIME),index=INDEX,load=LOAD,probe_version=1)
    require(recipe['runtime_sha256']==prior['runtime_sha256'] and recipe['salmon']==prior['salmon'],
            'Image or runtime differs from capacity test')
    report['recipe']=recipe
    print('PASS: all sequence shards and assembled FASTA verified',flush=True)
    require(not (pending.exists() and final.exists()),'Conflicting build directories')
    if final.exists():
        saved=check_saved(final,recipe)
        require(saved['status']=='index_verified','Unexpected completed index')
        report.update(saved)
        print('PASS: existing verified index matches. No rebuild.')
        return
    subprocess.run(['docker','image','inspect',recipe['salmon']['image']],stdout=subprocess.DEVNULL,check=True)
    lengths=v.shard.query_lengths(pilot.REF/'primary/tx2gene.tsv')
    genome.s.check_lengths(lengths)
    decoys=candidates(source,data['product'])
    print('Checking exact candidate duplicates against all transcripts',flush=True)
    pairs=expected_pairs(decoys,((h[0],seq.encode()) for h,seq in pilot.fasta(v.shard.SOURCE)))
    duplicates=dict(total=len(pairs),matching_transcripts=sum(n in lengths for n in pairs.values()),
                    pairs_sha256=v.shard.checksum(pairs))
    print('Expected duplicate decoys:',duplicates,flush=True)
    if pending.exists():
        saved=check_saved(pending,recipe)
        require(saved['status']=='built_pending_validation' and saved['duplicates']==duplicates,
                'Unexpected staged index')
        report.update(saved)
        deadline=time.monotonic()+cap.BUDGET
        print('Verified staged build. Resuming at synthetic load test.',flush=True)
    else:
        with tempfile.TemporaryDirectory(dir=base) as tmp:
            work=Path(tmp)/'reference'
            work.mkdir()
            panel=probes(work,lengths,decoys,prior)
            report.update(probes=panel,probe_reads=panel['transcript']+panel['genomic'],
                          decoys=len(decoys),duplicates=duplicates)
            deadline=build(work,source,decoys,report)
            report.update(status='built_pending_validation',built=core.utc())
            core.atomic_json(work/'manifest.json',report)
            work.rename(pending)
        if deadline-time.monotonic()<60:
            print('PAUSED: index staged. Rerun this command to validate the build.')
            return
    output='load_'+str(time.time_ns())
    args=list(LOAD)
    args[args.index('out')]=output
    cap.bounded(pending,'load',args,report,deadline)
    validate(pending,report,lengths,decoys,pairs,pending/output)
    report.update(status='index_verified',finished=core.utc())
    core.atomic_json(pending/'manifest.json',report)
    pending.rename(final)
    print(f'PASS: verified reference index at {final}/idx. No study reads processed.')


def main():
    import fcntl
    base=pilot.REF/'compact_decoy_v2'
    pending=base/(NAME+'.pending')
    final=base/NAME
    require(base.resolve()==base and base.is_dir() and not pending.is_symlink() and not final.is_symlink(),
            'Unexpected build path')
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        v.preflight(base,cap.HOST)
        require(cap.space(base)>=46*GIB,'Need 46 GiB free before launch')
        dest=core.ROOT.parent/'work/reference_index'
        dest.mkdir(exist_ok=True,parents=True)
        require(dest.resolve()==dest,'Unexpected evidence folder')
        path=dest/f'index-{time.time_ns()}.json'
        report=dict(status='starting',steps={},started=core.utc(),revision=subprocess.check_output(
            ['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip())
        try:
            run(base,pending,final,report)
        except Exception as exc:
            report.update(status='stopped',error=str(exc))
            raise
        finally:
            report['recorded']=core.utc()
            core.atomic_json(path,report)
            print(f'Report: {path}',flush=True)


if __name__=='__main__':
    main()
