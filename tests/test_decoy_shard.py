"""Verify interval conversion, masks, resource controls and observed pilot provenance."""
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import decoy_shard as m


class ShardTest(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)
        self.path=self.folder/'hits.paf'

    def test_pilot_record(self):
        m.check_pilot()

    def test_log_and_window_limits(self):
        log=('Kmer size = 16\nWindow size = 500\nSegment length = 500 (read split allowed)\n'
             'INFO, skch::Map::mapQuery, [count of mapped reads, reads qualified for mapping, total input reads] = [0, 4, 4]\n')
        bad=m.sketch_stats(log)
        self.assertEqual(bad['kmers_per_segment'],485)
        with self.assertRaisesRegex(ValueError,'window'):
            m.check_sketch(bad,4,4)
        good=m.sketch_stats(log.replace('size = 500','size = 10'))
        m.check_sketch(good,4,4)
        with self.assertRaisesRegex(ValueError,'counts'):
            m.check_sketch(good,5,4)
        with self.assertRaisesRegex(ValueError,'missing'):
            m.check_sketch(m.sketch_stats(''),4,4)

    def test_synthetic_reference_preserves_positive_target(self):
        def fake_map(folder,step,evidence,logdir):
            original=folder.parent if step=='tiny_reference_diagnostic' else folder/'diagnostic'
            ref=(folder/'masked.fa').read_bytes()
            self.assertEqual((folder/'query.fa').read_bytes(),(original/'query.fa').read_bytes())
            if step=='tiny_reference_diagnostic':
                self.assertEqual(len(ref),8113)
                (folder/'hits.paf').write_bytes(b'')
                return dict(window=500,kmers_per_segment=485)
            self.assertTrue(ref.startswith((original/'masked.fa').read_bytes()+b'>background\n'))
            self.assertEqual(len(b''.join(ref.split(b'>background\n')[1].splitlines())),65536)
            (folder/'hits.paf').write_text('similar1 8000 0 7999 + test_region 8000 0 7999 98\n')
            return dict(window=10,kmer=16,segment=500,kmers_per_segment=485,total=4,eligible=4)
        def stop_before_index(*args,**kwargs):
            self.assertEqual(args[1],'synthetic_index')
            self.assertNotIn('background',(self.folder/'combined.fa').read_text())
            raise RuntimeError('Reached index')
        with patch.object(m,'map2',side_effect=fake_map), patch.object(m.pilot,'run',side_effect=stop_before_index), patch('builtins.print'):
            with self.assertRaisesRegex(RuntimeError,'Reached index'):
                m.synthetic_control(self.folder,{},self.folder)

    def test_wrong_control_never_passes(self):
        def fake_map(folder,step,evidence,logdir):
            (folder/'hits.paf').write_text('unique1 8000 0 7999 + background 65536 0 7999 98\n')
            return dict(window=10,kmer=16,segment=500,kmers_per_segment=485,total=4,eligible=4)
        with patch.object(m,'map2',side_effect=fake_map), patch.object(m.pilot,'run') as index:
            with self.assertRaisesRegex(ValueError,'Unexpected synthetic'):
                m.synthetic_control(self.folder,{},self.folder)
            index.assert_not_called()

    def test_query_manifest(self):
        self.path.write_text('transcript_id\tlength\na.1\t500\nb.1\t31\n')
        self.assertEqual(m.query_lengths(self.path),{'a.1':500,'b.1':31})
        self.path.write_text('transcript_id\tlength\na.1\t500\na.1\t500\n')
        with self.assertRaises(ValueError):
            m.query_lengths(self.path)

    def test_inclusive_endpoint_and_merge(self):
        self.path.write_text('q 700 0 499 + chr22 1000 1 5 95\n'
                             'q 700 200 699 - chr22 1000 6 9 90\n'
                             'q 700 0 500 + chr22 1000 999 999 80\n')
        self.assertEqual(m.legacy_regions(self.path,'chr22',1000,{'q':700}),
                         (3,[(1,10),(999,1000)]))

    def test_bad_coordinates_or_ids(self):
        for line in ['q 700 0 499 + chr22 1000 1 1000 95',
                     'x 700 0 499 + chr22 1000 1 5 95',
                     'q 700 0 800 + chr22 1000 1 5 95',
                     'q 700 0 499 + chr22 1000 5 1 95',
                     'q 700 0 499 + chr22 1000 1 5 nan']:
            self.path.write_text(line+'\n')
            with self.assertRaises(ValueError):
                m.legacy_regions(self.path,'chr22',1000,{'q':700})

    def test_empty_mapping(self):
        self.path.write_text('')
        self.assertEqual(m.legacy_regions(self.path,'chr22',1000,{'q':700}),(0,[]))

    def test_decoy_sequence_split_no_artificial_junctions(self):
        bases=bytearray(b'A'*30+b'N'*5+b'C'*23+b'N'+b'G'*22)
        stats=m.write_decoys(self.folder,'chr22',bases,[(0,len(bases))])
        self.assertEqual(stats,dict(decoy_records=2,decoy_bases=53))
        with gzip.open(self.folder/'decoys.fa.gz','rt') as f:
            self.assertEqual(f.read(),'>decoy_chr22_0_30\n'+'A'*30+'\n>decoy_chr22_35_58\n'+'C'*23+'\n')
        self.assertEqual((self.folder/'intervals.tsv').read_text().splitlines()[-1],
                         'decoy_chr22_35_58\tchr22\t35\t58')

    @patch.object(m.os,'getgid',return_value=1000,create=True)
    @patch.object(m.os,'getuid',return_value=1000,create=True)
    def test_container_limits(self,uid,gid):
        source=Path('/verified/ref.fa.gz')
        cmd=m.map_command(self.folder,source,name='ngp-decoy-fixture')
        self.assertIn('--memory=8g',cmd)
        self.assertIn('--memory-swap=8g',cmd)
        self.assertIn('--cpus=4',cmd)
        self.assertIn(f'{source}:/query.fa.gz:ro',cmd)
        self.assertEqual(cmd[cmd.index('--network')+1],'none')
        self.assertEqual(cmd[cmd.index('-q')+1],'/query.fa.gz')
        self.assertEqual(cmd[cmd.index('-f')+1],'map')
        self.assertEqual(cmd[cmd.index('-s')+1],'500')
        self.assertEqual(cmd[cmd.index('--pi')+1],'80')
        self.assertEqual(cmd[cmd.index('--name')+1],'ngp-decoy-fixture')
        self.assertEqual(m.RECIPE['search_budget_seconds'],1200)


if __name__=='__main__':
    unittest.main()
