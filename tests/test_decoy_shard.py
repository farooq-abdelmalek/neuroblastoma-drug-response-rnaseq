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
