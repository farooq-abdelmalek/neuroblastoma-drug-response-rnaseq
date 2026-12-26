"""Exercise multi-contig mapping, checkpoint reuse and final FASTA assembly offline."""
import gzip
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import genome_candidates as g


class GenomeTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name).resolve()
        self.out=self.root/'output'
        self.out.mkdir()
        self.offsets={'chrM':(0,60),'chrUn_A':(61,60)}
        self.bases=bytearray(b'A'*60+b'N'+b'G'*60)
        self.hit='tx\t50\t0\t50\t+\tchrUn_A\t60\t2\t52\t50\t50\t60\tcg:Z:50=\n'

    def test_pilots(self):
        data=g.pilots()
        self.assertEqual(data['chr1']['regions']['extended']['bases'],6742886)
        self.assertEqual(data['chr1']['summary']['peak_container_bytes'],3222806528)

    def test_mask_and_contig_names(self):
        with gzip.open(self.root/'g.gz','wb') as f:
            f.write(b'>chr1 text\nACGT\n>chrUn_A\nGT\n>chrM\nAC\n')
        with gzip.open(self.root/'a.gz','wb') as f:
            f.write(b'#test\nchr1\tx\texon\t1\t2\t.\t+\t.\t.\nchrM\tx\texon\t2\t2\t.\t+\t.\t.\n')
        with patch.object(g,'CHROMS',('chr1',)):
            groups=list(g.masked_groups(g.chromosomes(self.root/'g.gz'),g.exons(self.root/'a.gz'),3))
            self.assertEqual(groups,[('chr1',b'NNGT',None),('other',b'GTNAN',{'chrUn_A':(0,2),'chrM':(3,2)})])
            with self.assertRaises(ValueError):
                list(g.masked_groups([('chr1',bytearray(b'AC'))],{'chr1':[1,3]},1))

    def test_translate_and_reject_crossing(self):
        path=self.root/'hits.paf'
        path.write_text(self.hit)
        def inspect():
            return g.s.mm.inspect(path,'other',self.bases,{'tx':b'G'*50},
                                  minimum_span=50,offsets=self.offsets)[1]
        self.assertEqual(inspect(),[(63,113)])
        self.assertEqual(list(g.decoys('other',self.bases,self.offsets,inspect())),
                         [('decoy_chrUn_A_2_52',b'G'*50)])
        with self.assertRaises(ValueError):
            list(g.decoys('other',self.bases,self.offsets,[(3,70)]))
        for bad in (self.hit.replace('chrUn_A','chrZ'),self.hit.replace('52','62')):
            path.write_text(bad)
            with self.assertRaises(ValueError):
                inspect()

    def test_pause_resume_and_product_tampering(self):
        def simulate(folder,step,report,**kw):
            self.assertEqual(kw['memory_gib'],6)
            self.assertEqual((folder/'masked.fa').read_text(),'>chrM\n'+'A'*60+'\n>chrUn_A\n'+'G'*60+'\n')
            (folder/'hits.paf').write_text(self.hit)
            report['steps'][step]=dict(version='mock',input_queries=1,seconds=2,peak_bytes=10)
        def run(seconds):
            return g.process(self.root,self.out,'other',self.bases,self.offsets,
                             dict(version='mock'),{},time.monotonic()+seconds,False)
        with patch.object(g.s.shard,'query_lengths',return_value={'tx':50}), \
             patch.object(g.s,'check_lengths'),patch.object(g.s,'batches',return_value=[{'tx':b'G'*50}]), \
             patch.object(g.s.mm,'execute',side_effect=simulate) as mapper,patch.object(g,'certify'), \
             patch.object(g.s.shutil,'disk_usage',return_value=type('Disk',(),dict(free=80*g.GIB))()):
            self.assertIsNone(run(0))
            result=run(500)
            self.assertEqual(result['regions']['strict']['count'],0)
            self.assertEqual(result['regions']['extended']['bases'],50)
            self.assertEqual(result,run(0))
            self.assertEqual(mapper.call_count,1)
            (self.out/'other.fa').write_text('changed')
            with self.assertRaisesRegex(ValueError,'changed'):
                run(500)

    def test_assembly(self):
        groups={}
        for i,name in enumerate(g.GROUPS):
            path=self.out/(name+'.fa')
            path.write_text(f'>decoy_{name}_0_50\n'+'C'*50+'\n')
            groups[name]=dict(contigs=170 if name=='other' else 1,regions=dict(
                extended=dict(bases=50,count=1,fasta_sha256=g.core.hash_file(path,'sha256'))))
        product=g.assemble(self.out,groups)
        self.assertEqual((product['count'],product['bases']),(25,1250))
        self.assertEqual(product,g.assemble(self.out,groups))
        (self.out/'extended.fa').write_text('unrelated')
        with self.assertRaisesRegex(ValueError,'differs'):
            g.assemble(self.out,groups)
        groups.pop('chrX')
        with self.assertRaisesRegex(ValueError,'incomplete'):
            g.assemble(self.out,groups)

    def test_require_exact_pilot_checkpoints(self):
        prior=g.pilots()
        import copy
        detail=copy.deepcopy(prior['chr1'])
        g.certify('chr1',detail,prior,True)
        detail['batches']['chr1_all_002']['sha256']='changed'
        with self.assertRaisesRegex(ValueError,'Pilot batch'):
            g.certify('chr1',detail,prior,True)
        detail['regions']['extended']['bases']-=1
        with self.assertRaisesRegex(ValueError,'Pilot intervals'):
            g.certify('chr1',detail,prior,False)

    def test_194_records_end_to_end(self):
        records=[(name,bytearray(b'G'*60)) for name in g.CHROMS]
        records.extend((name,bytearray(b'G'*60)) for name in ['chrM']+[f'scaffold_{i}' for i in range(169)])
        def fake(folder,step,report,**kw):
            name=(folder/'masked.fa').read_text().splitlines()[0][1:]
            (folder/'hits.paf').write_text(self.hit.replace('chrUn_A',name))
            report['steps'][step]=dict(version='mock',input_queries=1,seconds=2,peak_bytes=10)
        groups={}
        with patch.object(g.s.shard,'query_lengths',return_value={'tx':50}), \
             patch.object(g.s,'check_lengths'),patch.object(g.s,'batches',return_value=[{'tx':b'G'*50}]), \
             patch.object(g.s.mm,'execute',side_effect=fake),patch.object(g,'certify'), \
             patch.object(g.s.shutil,'disk_usage',return_value=type('Disk',(),dict(free=80*g.GIB))()), \
             patch.dict(g.s.FILTERS,{'strict':50}):
            for name,bases,offsets in g.masked_groups(records,{k:[0,1] for k in g.CHROMS}):
                groups[name]=g.process(self.root,self.out,name,bases,offsets,dict(version='mock'),
                                       {},time.monotonic()+500,False)
        result=g.assemble(self.out,groups)
        self.assertEqual(result['count'],25)
        self.assertIn('>decoy_chrM_2_52',(self.out/'extended.fa').read_text())


if __name__=='__main__':
    unittest.main()
