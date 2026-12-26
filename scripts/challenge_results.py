"""Audit the archived paired pilot before reporting any rates."""
from collections import Counter
import json
from validate_decoys import ARMS, STRATA, N, SEED, require, pilot


def load(name):
    return json.loads((pilot.META/(name+'.json')).read_text())


def verify(d):
    ref=load('chr22_minimap2')
    info=d['design']
    require(d['status']=='reference_challenge_only' and d['checkpoint']==ref['checkpoint']
            and d['regenerated']==ref['comparison'] and d['salmon']==ref['salmon']
            and d['minimap2']==ref['image'] and d['arm_order']==list(ARMS)
            and info['seed']==SEED and info['transcripts_skipped']==0,'Different pilot inputs')
    rows={}
    totals=[Counter() for _ in ARMS]
    for key,counts in d['paired_counts'].items():
        group,kind,ambiguity=key.split('/')
        for flags,n in counts.items():
            require(len(flags)==len(ARMS) and set(flags)<=set('tdu') and type(n)==int and n>0,
                    'Invalid transition')
            for i,flag in enumerate(flags):
                totals[i][flag]+=n
        rows[group,kind,ambiguity]=(sum(counts.values()),[
            sum(n for flags,n in counts.items() if flags[i]=='t') for i in range(len(ARMS))])
    require(len(rows)==20,'Unexpected group count')
    templates=0
    for group in (*STRATA,'transcript'):
        expected=ref['comparison']['queries'] if group=='transcript' else min(
            N,info['available_genomic_starts'][group])
        observed=0
        for label in ('ambiguous','distinct'):
            size=rows[group,'clean',label][0]
            require(size==rows[group,'one_sub',label][0],'Unpaired template count')
            observed+=size
        require(observed==expected,'Unexpected template total')
        templates+=expected
    require(templates==info['templates'],'Incorrect panel size')
    for arm,actual in zip(ARMS,totals):
        data=d['arms'][arm]
        require(dict(actual)==data['totals'] and data['input_decoys']==data['indexed_decoys'],
                'Mismatch with Salmon totals or indexed decoys')
    return rows


def transitions(d, source, kind, before, after):
    """Report transcript mappings lost and gained on identical distinct reads."""
    a,b=ARMS.index(before),ARMS.index(after)
    counts=d['paired_counts'][f'{source}/{kind}/distinct']
    lost=sum(n for flags,n in counts.items() if flags[a]=='t' and flags[b]!='t')
    gained=sum(n for flags,n in counts.items() if flags[a]!='t' and flags[b]=='t')
    return lost,gained


if __name__=='__main__':
    data=load('chr22_challenge')
    rows=verify(data)
    print(f"PASS: {2*data['design']['templates']:,} reads per reference, four reconciled outcome totals")
    for group in ('mash_only','mini_only','shared','outside','transcript'):
        for kind in ('clean','one_sub'):
            n,values=rows[group,kind,'distinct']
            print(group,kind,n,values,'baseline to union (lost, gained)',
                  transitions(data,group,kind,'baseline','union'))
