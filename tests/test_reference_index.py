"""Verify the genome report, exact duplicates, synthetic validation and safe publication."""
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import build_reference_index as b
import genome_results as r


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name).resolve()
        self.source=self.root/'extended.fa'
        self.seq=b'ACGT'*12+b'AC'
        self.source.write_bytes(b'>decoy_chr1_1_51\n'+self.seq+b'\n')
        self.product=dict(count=1,bases=50)

    def test_archive(self):
        d=r.g.load('genome_candidates')
        result=r.audit(d)
        self.assertEqual((result['count'],result['bases'],result['contigs']),(90834,103166089,194))
        self.assertEqual(result['mapper_seconds'],3151.91)
        d['groups']['chr10']['regions']['extended']['bases']+=1
        with self.assertRaisesRegex(ValueError,'totals'):
            r.audit(d)

    def test_reject_partial_or_changed_recipe(self):
        d=r.g.load('genome_candidates')
        d['groups'].pop('other')
        with self.assertRaises(ValueError):
            r.audit(d)
        d=r.g.load('genome_candidates')
        d['recipe']['k']=31
        with self.assertRaises(ValueError):
            r.audit(d)

    def test_invalid_fasta(self):
        self.assertEqual(list(b.candidates(self.source,self.product).values()),[self.seq])
        for a in [b'ACG',self.seq+b'G',b'N'*50]:
            self.source.write_bytes(b'>decoy_chr1_1_51\n'+a+b'\n')
            with self.assertRaises(ValueError):
                b.candidates(self.source,self.product)

    def test_group_files_and_assembled_digest(self):
        data=dict(groups={},recipe={'k':23})
        combined=b''
        for name in r.g.GROUPS:
            record=f'>decoy_{name}_0_50\n'.encode()+self.seq+b'\n'
            combined+=record
            (self.root/(name+'.fa')).write_bytes(record)
            detail=dict(contigs=170 if name=='other' else 1,
                        key=dict(group=name,recipe=data['recipe']),
                        steps=dict(test=dict(seconds=1,peak_bytes=2)),
                        regions=dict(extended=dict(fasta_sha256=r.sha256(record).hexdigest())))
            file=self.root/(name+'.json')
            b.core.atomic_json(file,dict(detail,sha256=r.s.shard.checksum(detail)))
            data['groups'][name]=dict(contigs=detail['contigs'],regions=detail['regions'],
                                     evidence_sha256=b.digest(file),mapper_seconds=1,peak_bytes=2)
        self.source.write_bytes(combined)
        data['product']=dict(bytes=len(combined),sha256=b.digest(self.source))
        with patch.object(r.g,'certify'):
            self.assertEqual(r.files(self.root,data,{}),self.source)
            self.source.write_bytes(combined[::-1])
            with self.assertRaisesRegex(ValueError,'Assembled'):
                r.files(self.root,data,{})
            (self.root/'chrY.fa').write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'shard'):
                r.files(self.root,data,{})

    def test_duplicates(self):
        decoys={'a':b'AC','b':b'AC','c':b'GT','d':b'GT','e':b'TT'}
        pairs=b.expected_pairs(decoys,[('tx1',b'AC'),('tx2',b'AC')])
        self.assertEqual(pairs,{'a':'tx1','b':'tx1','d':'c'})
        table=self.root/'clusters'
        log=self.root/'log'
        table.write_text('RetainedRef\tDuplicateRef\ntx1\ttx2\ntx1\ta\ntx1\tb\nc\td\n')
        log.write_text('There were 3 duplicate decoy sequences.')
        b.check_pairs(table,log,decoys,pairs,2)
        with self.assertRaisesRegex(ValueError,'loss'):
            b.check_pairs(table,log,decoys,pairs,1)
        log.write_text('There were 2 duplicate decoy sequences.')
        with self.assertRaisesRegex(ValueError,'mismatch'):
            b.check_pairs(table,log,decoys,pairs,2)

    def test_staged_build_resume_and_reuse(self):
        ref=self.root/'primary.fa.gz'
        with gzip.open(ref,'wb') as f:
            f.write(b'>tx\n'+b'C'*500+b'\n')
        prior=r.g.load('index_capacity')
        path=self.root/'panel.fq'
        b.v.write_reads(path,[('tx',b'C'*50)])
        prior.update(probe_reads=1,probe_sha256=b.digest(path))
        data=r.g.load('genome_candidates')
        data['product']=self.product
        pending=self.root/'pending'
        final=self.root/'final'
        calls=[]
        def fake(work,step,args,report,deadline):
            calls.append(step)
            if step=='index':
                self.assertTrue((work/'combined.fa').read_bytes().endswith(self.source.read_bytes()))
                (work/'index.log').write_text('index done')
                idx=work/'idx'
                idx.mkdir()
                for name in ['info.json','versionInfo.json']:
                    (idx/name).write_text('{}')
                (idx/'duplicate_clusters.tsv').write_text('RetainedRef\tDuplicateRef\n')
                return
            if len(calls)==2:
                raise RuntimeError('interrupted synthetic load')
            out=work/args[args.index('-o')+1]
            aux=out/'aux_info'
            aux.mkdir(parents=True)
            (out/'quant.sf').write_text('Name\tLength\ntx\t500\n')
            (aux/'meta_info.json').write_text(json.dumps(dict(num_processed=2,num_mapped=1,
                num_decoy_targets=1,num_decoy_fragments=1)))
            (aux/'unmapped_names.txt').write_text('r1 d\n')
        def run():
            report=dict(steps={})
            b.run(self.root,pending,final,report)
            return report
        with patch.object(r.g,'load',side_effect=lambda n:prior if n=='index_capacity' else data), \
             patch.object(r.g,'pilots'),patch.object(r,'audit'),patch.object(r,'files',return_value=self.source), \
             patch.object(b.check_capacity,'check'),patch.object(b.pilot,'verify_reference'), \
             patch.object(b.v.shard,'check_pilot'),patch.object(b.v.shard,'SOURCE',ref), \
             patch.object(b.v.shard,'query_lengths',return_value={'tx':500}),patch.object(r.s,'check_lengths'), \
             patch.object(b.subprocess,'run'),patch.object(b.cap,'bounded',side_effect=fake):
            with self.assertRaisesRegex(RuntimeError,'interrupted'):
                run()
            self.assertTrue(pending.exists())
            self.assertFalse(final.exists())
            self.assertEqual(run()['status'],'index_verified')
            self.assertEqual(run()['status'],'index_verified')
            self.assertEqual(calls,['index','load','load'])
            (final/'idx/info.json').write_text('altered')
            with self.assertRaisesRegex(ValueError,'mismatch'):
                run()


if __name__=='__main__':
    unittest.main()
