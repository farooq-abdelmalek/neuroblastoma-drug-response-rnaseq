"""Audit the archived genome screen and its physical candidate FASTA."""
import json
import re
from hashlib import sha256

import genome_candidates as g
from prepare_reference import require, core, GIB

s=g.s


def audit(data):
    prior=g.pilots()
    expected=dict(image=s.mm.IMAGE,args=s.mm.ARGS,filters=s.FILTERS,k=s.pilot.K,
                  reference=prior['chr1']['reference_sha256'],batch=s.LIMIT,
                  version=prior['chr22']['steps']['chr22_repeat']['version'],layout=1)
    groups=data['groups']
    require(data['status']=='genome_candidates_only' and data['recipe']==expected
            and data['memory_gib']==6 and set(groups)==set(g.GROUPS),'Unexpected screen recipe or groups')
    product=data['product']
    count=bases=0
    for name in g.GROUPS:
        item=groups[name]
        a,b=(item['regions'][k] for k in ('strict','extended'))
        require(item['contigs']==(170 if name=='other' else 1)
                and 0<item['peak_bytes']<=6*GIB and item['mapper_seconds']>0
                and 0<=a['bases']<=b['bases'] and a['bases']>=500*a['count']>=0
                and b['bases']>=50*b['count']>0,'Invalid region or resource summary: '+name)
        for digest in (item['evidence_sha256'],a['fasta_sha256'],b['fasta_sha256']):
            require(re.fullmatch('[a-f0-9]{64}',digest),'Invalid digest')
        if name in prior:
            for arm,values in prior[name]['regions'].items():
                require(all(item['regions'][arm][k]==v for k,v in values.items()),'Pilot metrics changed')
        bases+=b['bases']
        count+=b['count']
    require(count==product['count'] and bases==product['bases'] and bases<product['bytes']
            and re.fullmatch('[a-f0-9]{64}',product['sha256']),'Inconsistent assembled totals')
    return dict(count=count,bases=bases,contigs=sum(r['contigs'] for r in groups.values()),
                mapper_seconds=round(sum(r['mapper_seconds'] for r in groups.values()),2),
                peak_bytes=max(r['peak_bytes'] for r in groups.values()))


def files(folder,report,prior):
    """Check all per-group manifests, sequence files and their concatenation."""
    digest=sha256()
    for name in g.GROUPS:
        row=report['groups'][name]
        path=folder/(name+'.json')
        require(not path.is_symlink() and core.hash_file(path,'sha256')==row['evidence_sha256'],
                'Changed group manifest: '+name)
        detail=json.loads(path.read_text())
        checksum=detail.pop('sha256')
        require(checksum==s.shard.checksum(detail) and detail['key']['group']==name
                and detail['key']['recipe']==report['recipe'] and detail['regions']==row['regions']
                and detail['contigs']==row['contigs'],'Group identity mismatch: '+name)
        g.certify(name,detail,prior,False)
        require(round(sum(x['seconds'] for x in detail['steps'].values()),2)==row['mapper_seconds']
                and max(x['peak_bytes'] for x in detail['steps'].values())==row['peak_bytes'],
                'Resource evidence changed: '+name)
        part=folder/(name+'.fa')
        require(not part.is_symlink() and core.hash_file(part,'sha256')==row['regions']['extended']['fasta_sha256'],
                'Changed sequence shard: '+name)
        digest.update(part.read_bytes())
    product=report['product']
    target=folder/'extended.fa'
    require(not target.is_symlink() and target.stat().st_size==product['bytes']
            and core.hash_file(target,'sha256')==product['sha256']==digest.hexdigest(),
            'Assembled sequence digest mismatch')
    return target


if __name__=='__main__':
    print('Archived assembly:',audit(g.load('genome_candidates')))
