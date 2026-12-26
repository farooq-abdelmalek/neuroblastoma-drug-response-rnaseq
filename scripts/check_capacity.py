"""Check archived target capacity evidence without rerunning the build."""
from challenge_results import load, verify
from prepare_reference import require, GIB


def check(d):
    challenge=load('chr22_challenge')
    verify(challenge)
    primary=load('primary_report')['metrics']
    arm=challenge['arms']['union']
    t=d['targets']
    require(d['status']=='capacity_only' and d['salmon']==challenge['salmon']
            and d['minimap2']==challenge['minimap2'] and d['regenerated']==challenge['regenerated']
            and d['pilot_fasta_sha256']==arm['fasta_sha256'],'Different capacity inputs')
    require(d['decoys']==arm['indexed_decoys']==t['indexed_decoys']
            and primary['primary_transcripts']==t['expected']==t['reported']
            and t['missing_count']==0 and not t['first_missing']
            and 0<=t['under_k']<=primary['shorter_than_31']
            and 0<t['mapped_probes']<=d['probe_reads'],'Capacity target counts disagree')
    for step in ('index','load'):
        e=d['steps'][step]
        require(e['exit_code']==0 and not e['oom_killed'] and 'stop' not in e
                and 0<e['peak_bytes']<=8*GIB and 0<d['index_bytes']<=e['max_observed_scratch']
                and e['seconds']>0,'Missing or failed capacity measurement')
    return d['probe_reads']-t['mapped_probes']


if __name__=='__main__':
    d=load('index_capacity')
    missing=check(d)
    for s in ('index','load'):
        step=d['steps'][s]
        print(f"{s}: {step['seconds']:.2f} seconds, {step['peak_bytes']/GIB:.2f} GiB peak")
    print(f"PASS: archived capacity report. All IDs present, {missing} synthetic probes did not map.")
