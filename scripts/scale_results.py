"""Reconcile the archived chromosome 22 retry with both earlier simulations."""
from collections import Counter
import scale_chr22 as screen
from challenge_results import load, verify, require, STRATA


def audit(data):
    previous=load('chr22_scale_stop')
    pilot=load('chr22_challenge')
    rows=verify(pilot)
    screen.check_replay(data,previous)
    order=screen.ORDER
    require(data['status']=='chr22_screen_only' and data['arm_order']==list(order)
            and data['panel_sha256']==pilot['panel_sha256']
            and data['arms']['union']==pilot['arms']['union']
            and data['filters']==screen.FILTERS and data['args']==screen.mm.ARGS
            and data['minimap2']==screen.mm.IMAGE, 'Screen design changed')
    for key,batch in data['batches'].items():
        require(batch['reused'] and data['steps'][key]==previous['steps'][key],
                'Search batch was not replayed')
    for arm in order:
        meta=data['arms'][arm]
        if arm in previous['arms']:
            require(meta==previous['arms'][arm],'Retry disagrees with prior results')
        if arm!='union':
            require(data['regions'][arm]==dict(count=meta['input_decoys'],bases=meta['bases']),
                    'Different input regions')
        check=data['decoy_audit'][arm]
        pairs=check['observed_pairs']
        n=len(pairs)
        require(pairs==check['exact_duplicates'] and (not n or check['cluster_table'])
                and check['log_counts']==([n] if n else [])
                and meta['indexed_decoys']+n==meta['input_decoys']
                and not (set(pairs)&set(pairs.values())), 'Duplicate accounting mismatch')
    require(set(data['paired_counts'])==set(pilot['paired_counts']),'Strata changed')
    totals=[Counter() for _ in order]
    report={}
    for group,counts in data['paired_counts'].items():
        key=tuple(group.split('/'))
        size,prior=rows[key]
        require(sum(counts.values())==size,'Stratum size changed')
        flags=[Counter() for _ in order]
        for pattern,n in counts.items():
            require(len(pattern)==3 and set(pattern)<=set('tdu') and type(n)==int and n>0,
                    'Invalid outcome pattern')
            for i,c in enumerate(pattern):
                flags[i][c]+=n
                totals[i][c]+=n
        union=Counter()
        for pattern,n in pilot['paired_counts'][group].items():
            union[pattern[-1]]+=n
        require(flags[0]==union,'Control stratum changed')
        if key[-1]=='distinct':
            report[key[:2]]=(size,[prior[0]]+[f['t'] for f in flags])
    for arm,c in zip(order,totals):
        require(sum(c.values())==65536 and c==data['arms'][arm]['totals'],'Totals mismatch')
    return report


def pool(rows,sources=STRATA,kinds=('clean','one_sub')):
    subset=[rows[g,k] for g in sources for k in kinds]
    return sum(n for n,_ in subset),[sum(col) for col in zip(*(v for _,v in subset),strict=True)]


if __name__=='__main__':
    rows=audit(load('chr22_scale'))
    print('PASS: all 10 checkpoints, duplicate assignments, control strata and 65,536 reads per arm')
    print('Transcript mappings in order: no decoys, pilot union, strict, extended')
    for label,groups in [('genomic',STRATA),('transcript',['transcript'])]:
        print(label,pool(rows,groups))
