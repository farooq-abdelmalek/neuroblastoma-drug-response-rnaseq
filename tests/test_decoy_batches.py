"""Exercise the chromosome checkpoint protocol with tiny mock mapper outputs."""
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import decoy_shard as m


class BatchTest(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work=Path(tmp.name).resolve()
        self.cache=self.work/'cache'
        self.source=self.work/'input.fa.gz'
        self.lengths=dict(a=500,short=499,b=700,c=501,d=502,e=510)
        with gzip.open(self.source,'wt') as f:
            for name,size in self.lengths.items():
                f.write(f'>{name}\n'+'A'*size+'\n')
        (self.work/'masked.fa').write_text('>chr22\n'+'G'*100+'\n')
        self.calls=[]
        self.fail=None
        self.wrong_count=False

    def mapper(self,work,step,evidence,**kwargs):
        self.calls.append(step)
        self.assertFalse((work/'hits.paf').exists())
        ids=[s[1:] for s in (work/'query.fa').read_text().splitlines() if s.startswith('>')]
        self.assertEqual(ids,{'chr22_001':['a','b'],'chr22_002':['c','d'],'chr22_003':['e']}[step])
        lines={'a':'a 500 0 499 + chr22 100 2 32 97\n',
               'c':'c 501 0 499 + chr22 100 30 55 96\n','e':''}
        line=lines[ids[0]]
        (work/'hits.paf').write_text(line)
        if step==self.fail:
            raise RuntimeError('interrupted')
        stats=dict(kmer=16,segment=500,kmers_per_segment=485,window=10,
                   total=len(ids),eligible=len(ids),mapped=int(bool(line))+int(self.wrong_count))
        evidence['steps'][step]=dict(sketch=stats,seconds=12,exit_code=0,time_budget_exceeded=False)
        return stats

    def search(self):
        self.ev=dict(reference={'primary':'fixture'},revision='example',steps={})
        with patch.dict(m.RECIPE,batch_size=2),patch.object(m,'map2',self.mapper),patch('builtins.print'):
            return m.batch_map(self.work,self.cache,self.source,self.lengths,100,self.ev,self.work)

    def test_partial_resume_and_empty_final_batch(self):
        self.fail='chr22_002'
        with self.assertRaisesRegex(RuntimeError,'interrupted'):
            self.search()
        self.assertEqual([p.name for p in self.cache.iterdir()],['chr22_001.json'])
        self.fail=None
        self.assertEqual(self.search(),(2,[(2,56)]))
        self.assertEqual(self.calls,['chr22_001','chr22_002','chr22_002','chr22_003'])
        self.assertTrue(self.ev['checkpoints']['chr22_001']['reused'])
        self.assertEqual(self.ev['verified_queries'],5)
        self.assertEqual(self.search(),(2,[(2,56)]))
        self.assertEqual(len(self.calls),4)

    def test_budget_pauses_before_next_batch(self):
        with patch.object(m.time,'monotonic',side_effect=[0,1120]):
            self.assertIsNone(self.search())
        self.assertEqual(self.ev['verified_queries'],2)
        self.assertEqual(self.search(),(2,[(2,56)]))
        self.assertEqual(len(self.calls),3)

    def test_changed_interval_rejected(self):
        self.search()
        first=self.cache/'chr22_001.json'
        data=json.loads(first.read_text())
        data['spans'][0][0]=1
        first.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError,'checkpoint'):
            self.search()

    def test_changed_mask_rejected(self):
        self.search()
        (self.work/'masked.fa').write_text('>chr22\n'+'T'*100+'\n')
        with self.assertRaisesRegex(ValueError,'checkpoint'):
            self.search()

    def test_changed_sequence_rejected(self):
        self.search()
        data=gzip.decompress(self.source.read_bytes()).replace(b'A',b'T',1)
        self.source.write_bytes(gzip.compress(data))
        with self.assertRaisesRegex(ValueError,'checkpoint'):
            self.search()

    def test_disagreeing_mapper_count_never_saved(self):
        self.wrong_count=True
        with self.assertRaisesRegex(ValueError,'Mapped transcript'):
            self.search()
        self.assertFalse(list(self.cache.iterdir()))

    def test_reordered_or_missing_transcript(self):
        for manifest in (dict(reversed(list(self.lengths.items()))),dict(a=500)):
            with self.assertRaises(ValueError):
                list(m.query_batches(self.source,manifest,2))


if __name__=='__main__':
    unittest.main()
