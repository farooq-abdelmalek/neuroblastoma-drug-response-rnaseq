"""Reconcile the frozen Salmon build. Optional read-only checks use only reference data."""
import argparse
from collections import Counter
import json
import re

import build_reference_index as b
from prepare_reference import require, GIB, core

g=b.genome.g
v=b.v
PIN='4fa7fca4ba5acf6494104bd230482401e83c1e80734c8f241945942e00c7c018'


def check(data):
    search=g.load('genome_candidates')
    prior=g.load('index_capacity')
    b.check_capacity.check(prior)
    b.genome.audit(search)
    expected=dict(reference=search['recipe']['reference'],decoys=search['product'],
                  salmon=b.pilot.IMAGES['salmon'],runtime_sha256=b.digest(b.pilot.SALMON_RUNTIME),
                  index=b.INDEX,load=b.LOAD,probe_version=1)
    require(data['status']=='index_verified' and data['recipe']==expected
            and expected['runtime_sha256']==prior['runtime_sha256'],'Different recipe or incomplete build')
    for key,args in [('index',b.INDEX),('load',b.LOAD)]:
        run=data['steps'][key]
        cmd=run['command'].copy()
        if key=='load':
            i=cmd.index('-o')+1
            require(re.fullmatch('load_[0-9]+',cmd[i]),'Unexpected validation folder')
            cmd[i]='out'
        require(cmd==['salmon',*args] and run['exit_code']==0 and not run['oom_killed']
                and 'stop' not in run and 0<run['peak_bytes']<=8*GIB and run['seconds']>0
                and 0<data['index_bytes']<=run['max_observed_scratch']<b.cap.SCRATCH,
                'Failed or unexpected step: '+key)
    files=data['files']
    expected_files={'complete_ref_lens.bin','ctable.bin','ctg_offsets.bin','duplicate_clusters.tsv',
                    'info.json','pre_indexing.log','refAccumLengths.bin','ref_indexing.log',
                    'reflengths.bin','refseq.bin','sshash.bin','versionInfo.json'}
    require(set(files)==expected_files
            and all(re.fullmatch('[a-f0-9]{64}',x) for x in files.values()),'Index inventory changed')
    t=data['targets']
    require(t['expected']==t['reported']==g.load('primary_report')['metrics']['primary_transcripts']
            and not t['first_missing'] and t['missing_count']==0
            and t['under_k']==prior['targets']['under_k'],'Target count mismatch')
    dup=data['duplicates']
    require(t['indexed_decoys']+dup['total']==data['decoys']==search['product']['count']
            and 0<=dup['matching_transcripts']<=dup['total'],'Decoy count mismatch')
    probes=data['probes']
    require(probes['transcript']==prior['probe_reads'] and probes['genomic']==(data['decoys']+9)//10
            and probes['transcript']+probes['genomic']==data['probe_reads'],'Probe count mismatch')
    out=data['probe_outcomes']
    for key in ('transcript','genomic'):
        counts=out[key]
        require(set(counts)<=set('tdu') and all(type(n)==int and n>=0 for n in counts.values())
                and sum(counts.values())==probes[key],'Probe denominator mismatch')
    require(out['transcript']['t']+out['genomic'].get('t',0)==t['mapped_probes']
            and out['transcript']['t']>0 and out['genomic']['d']>0,'Unexpected probe totals')
    print(f"PASS: {t['reported']:,} transcript IDs, {t['indexed_decoys']:,} indexed decoys, "
          f"{dup['total']} duplicates, {data['probe_reads']:,} probe outcomes")


def overlap(probes,flags,sequences):
    shared=v.present(set(probes),sequences)
    counts={'exact_transcript_match':Counter(),'no_exact_transcript_match':Counter()}
    for seq,flag in zip(probes,flags,strict=True):
        key='exact_transcript_match' if v.canonical(seq) in shared else 'no_exact_transcript_match'
        counts[key][flag]+=1
    return counts


def local(folder,data,scan):
    stored=b.check_saved(folder,data['recipe'])
    require(stored=={k:val for k,val in data.items() if k!='recorded'}
            and b.cap.size(folder/'idx')==data['index_bytes'],'Local build differs from archived report')
    cmd=data['steps']['load']['command']
    out=folder/cmd[cmd.index('-o')+1]
    require(out.resolve()==out,'Redirected validation directory')
    mapping=b.pilot.REF/'primary/tx2gene.tsv'
    products=g.load('primary_report')['products']
    require(b.digest(mapping)==products['tx2gene.tsv'],'Changed transcript map')
    replay=dict(probe_reads=data['probe_reads'],decoys=data['decoys'])
    b.cap.reconcile(out,v.shard.query_lengths(mapping),replay)
    require(replay['targets']==data['targets'],'Local transcript reconciliation changed')
    aux=out/'aux_info'
    flags=v.outcomes(aux/'unmapped_names.txt',json.loads((aux/'meta_info.json').read_text()),data['probe_reads'])
    n=data['probes']['transcript']
    require(dict(transcript=dict(Counter(flags[:n])),genomic=dict(Counter(flags[n:])))==data['probe_outcomes'],
            'Local probe outcomes changed')
    print(f"PASS: all {len(stored['files'])} index files, transcript IDs and saved probe outcomes verified",flush=True)
    if not scan:
        return
    require(b.digest(v.shard.SOURCE)==products['primary.fa.gz'],'Changed transcript reference')
    probes=(folder/'probe.fq').read_bytes().splitlines()[1::4][n:]
    require(len(probes)==data['probes']['genomic'] and all(len(p)==50 for p in probes),'Probe size changed')
    def sequences():
        for i,(_,seq) in enumerate(b.pilot.fasta(v.shard.SOURCE),1):
            if i%100000==0:
                print(f'Checked {i:,} transcript records',flush=True)
            yield seq.encode('ascii')
    print('Checking genomic probes for exact 50-base transcript matches on either strand',flush=True)
    counts=overlap(probes,flags[n:],sequences())
    require(sum(counts.values(),Counter())==Counter(data['probe_outcomes']['genomic']),
            'Unreconciled overlap table')
    print('Genomic probes by exact transcript match (t transcript, d decoy, u unmapped)')
    print(json.dumps(counts,sort_keys=True))
    print('PASS: reference-only overlap audit. No study reads processed.')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',action='store_true',help='Rehash the installed WSL index')
    parser.add_argument('--overlap',action='store_true',help='Include local checks and a 50-base scan')
    args=parser.parse_args()
    require(b.digest(b.pilot.META/'salmon_index.json')==PIN,'Archived report bytes changed')
    data=g.load('salmon_index')
    check(data)
    if args.local or args.overlap:
        local(b.pilot.REF/'compact_decoy_v2'/b.NAME,data,args.overlap)


if __name__=='__main__':
    main()
