"""Reference-only pilot controls and cross-run audit checks."""
import gzip
from pathlib import Path
import tempfile
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import scale_chr22 as s


class ScaleTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name).resolve()

    def test_capacity(self):
        report=s.results.load('index_capacity')
        self.assertEqual(s.check_capacity.check(report),57)
        report['steps']['index']['oom_killed']=True
        with self.assertRaises(ValueError):
            s.check_capacity.check(report)

    def test_lengths_and_order(self):
        source=self.folder/'queries.fa.gz'
        with gzip.open(source,'wt') as f:
            for n in (27,49,50,51,501):
                f.write(f'>q{n}\n'+'A'*n+'\n')
        lengths={f'q{n}':n for n in (27,49,50,51,501)}
        batches=list(s.batches(source,lengths,limit=2))
        self.assertEqual([list(b) for b in batches],[['q50','q51'],['q501']])
        with self.assertRaises(ValueError):
            list(s.batches(source,dict(reversed(list(lengths.items())))))

    def test_strict_filter_unchanged(self):
        path=self.folder/'hits.paf'
        path.write_text('x\t300\t0\t300\t+\tchr22\t700\t1\t301\t300\t300\t60\tcg:Z:300=\n')
        args=(path,'chr22',b'A'*700,{'x':b'A'*300})
        self.assertEqual(s.mm.inspect(*args)[1],[])
        self.assertEqual(s.mm.inspect(*args,minimum_span=50)[1],[(1,301)])

    def test_membership_and_changed_checkpoint(self):
        key=dict(n=2,version='mock')
        stats=dict(queries=2,seeded_spans=1,seeded_bases=6)
        record=dict(key=key,run=dict(input_queries=2,version='mock'),strict=(stats,[(0,6)]))
        mask=dict(strict=bytearray(10))
        s.consume(record,key,mask)
        self.assertEqual(sum(mask['strict']),6)
        with self.assertRaises(ValueError):
            s.consume(record,dict(key,n=3),mask)
        record['strict']=(stats,[(5,11)])
        with self.assertRaises(ValueError):
            s.consume(record,key,mask)

    def test_pairing(self):
        reads=[('test/clean/distinct',b'A')]*2
        flags=dict(union='td',strict='ut',extended='dd')
        prior=dict(paired_counts={'test/clean/distinct':{'uuut':1,'tttd':1}})
        self.assertEqual(s.score(reads,flags,prior)['test/clean/distinct'],{'tud':1,'dtd':1})
        with self.assertRaises(ValueError):
            s.score(reads,dict(flags,union='tt'),prior)

    def test_cache_reuse_and_tamper(self):
        seq=b'A'*600
        q={'x':b'A'*500}
        key=dict(key=dict(masked_sha256=s.v.audit.fasta_digest([('chr22',seq)])))
        def fake(folder,step,report,**kwargs):
            self.assertEqual(kwargs['memory_gib'],4)
            (folder/'hits.paf').write_text('x\t500\t0\t500\t+\tchr22\t600\t0\t500\t500\t500\t60\tcg:Z:500=\n')
            report['steps'][step]=dict(version='mock',input_queries=1)
        def run():
            report=dict(steps=dict(chr22_repeat=dict(version='mock')),regions={},batches={})
            return s.screen(self.folder,key,seq,report)
        with patch.object(s.shard,'query_lengths',return_value={'x':500}), \
             patch.object(s,'batches',return_value=[q]), \
             patch.object(s,'check_lengths'),patch.object(s.mm,'execute',side_effect=fake) as mapper, \
             patch.object(s.shutil,'disk_usage',return_value=type('Disk',(),dict(free=80*s.GIB))()):
            self.assertEqual(run()['extended'],[(0,500)])
            self.assertEqual(run()['strict'],[(0,500)])
            self.assertEqual(mapper.call_count,1)
            path=next(self.folder.rglob('*.json'))
            path.write_text(path.read_text().replace('mock','wrong'))
            with self.assertRaisesRegex(ValueError,'checksum'):
                run()


if __name__=='__main__':
    unittest.main()
