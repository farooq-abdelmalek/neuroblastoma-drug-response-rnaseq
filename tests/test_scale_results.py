"""Offline checks for screen interpretation and reusable first chromosome batches."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import chr1_candidates as candidate
from scale_results import audit, pool, load
from chr1_candidates import s


class ScreenReportTests(unittest.TestCase):
    def setUp(self):
        self.data=load('chr22_scale')

    def test_denominators(self):
        rows=audit(self.data)
        self.assertEqual(pool(rows),(31106,[9430,331,1751,1532]))
        self.assertEqual(pool(rows,['transcript']),(32650,[32649,32644,32648,32648]))

    def test_changed_control(self):
        counts=self.data['paired_counts']['transcript/clean/distinct']
        counts['ttt']-=1
        counts['utt']=1
        with self.assertRaisesRegex(ValueError,'Control'):
            audit(self.data)

    def test_unreconciled_decoy(self):
        self.data['decoy_audit']['strict']['observed_pairs'].popitem()
        with self.assertRaisesRegex(ValueError,'Duplicate'):
            audit(self.data)

    def test_changed_totals(self):
        self.data['arms']['extended']['totals']['d']+=1
        with self.assertRaisesRegex(ValueError,'Totals'):
            audit(self.data)

    def test_resource_check(self):
        d=self.data
        run=dict(queries_checked=d['queries_checked'],excluded_shorter_than_50=102,
                 steps={},batches={})
        for i in range(1,11):
            name=f'chr1_all_{i:03d}'
            run['steps'][name]=dict(d['steps'][f'chr22_all_{i:03d}'])
            run['batches'][name]={}
        self.assertEqual(candidate.summarize(run,d)['mapper_seconds'],123.51)
        run['steps'][name]['peak_bytes']=7*s.GIB
        with self.assertRaisesRegex(ValueError,'resources'):
            candidate.summarize(run,d)

    def test_chromosome_specific_cache(self):
        seq=bytearray(b'ACGT'*150)
        q={'x':bytes(seq[:500])}
        key=dict(key=dict(masked_sha256=s.v.audit.fasta_digest([('chr1',seq)])))
        def fake(folder,step,report,**kwargs):
            self.assertEqual(kwargs['memory_gib'],6)
            self.assertEqual(step,'chr1_all_001')
            (folder/'hits.paf').write_text('x\t500\t0\t500\t+\tchr1\t600\t0\t500\t500\t500\t60\tcg:Z:500=\n')
            report['steps'][step]=dict(version='mock',input_queries=1)
        with tempfile.TemporaryDirectory() as tmp, patch.object(s.shard,'query_lengths',return_value={'x':500}), \
             patch.object(s,'batches',return_value=[q]),patch.object(s,'check_lengths'), \
             patch.object(s.mm,'execute',side_effect=fake) as mapper, \
             patch.object(s.shutil,'disk_usage',return_value=type('Disk',(),dict(free=80*s.GIB))()):
            for reuse in [False,True]:
                report=dict(steps={},regions={},batches={})
                regions=s.screen(Path(tmp).resolve(),key,seq,report,chrom='chr1',memory_gib=6,version='mock')
                self.assertEqual(regions['extended'],[(0,500)])
                self.assertEqual(report['batches']['chr1_all_001']['reused'],reuse)
            self.assertEqual(mapper.call_count,1)
            self.assertFalse((Path(tmp)/'mm2_chr22_v1').exists())


if __name__=='__main__':
    unittest.main()
