"""Small fixtures for chromosome 22 overlap accounting."""
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import audit_chr22 as a
import index_pilot as pilot


class OverlapTests(unittest.TestCase):
    def test_digest_matches_mapper_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'test.fa'
            records = [('test','ACGT'*41),('two','A'*80)]
            pilot.write_fasta(path,records)
            self.assertEqual(a.fasta_digest([(n,bytearray(s,'ascii')) for n,s in records]),
                             hashlib.sha256(path.read_bytes()).hexdigest())

    def test_both_strands_and_repeated_segments(self):
        parts = [b'A'*50,b'A'*50]
        queries = [('forward',b'A'*60),('reverse',b'T'*50),
                   ('short',b'A'*23+b'C'*27),('absent',b'C'*50)]
        stats = a.overlap(parts,queries,23)
        self.assertEqual(stats['transcripts_with_match'],3)
        self.assertEqual(stats['distinct_forward_words'],1)
        self.assertEqual(a.overlap(parts,queries,50)['transcripts_with_match'],2)

    def test_no_bridging_gaps_or_masks(self):
        seq = bytearray(b'A'*30+b'N'+b'C'*30+b'G'*22)
        parts = list(a.regions(seq,[(0,len(seq))]))
        self.assertEqual(parts,[b'A'*30,b'C'*30+b'G'*22])
        self.assertEqual(a.overlap(parts,[('cross',b'A'*15+b'C'*15)],23)['transcripts_with_match'],0)
        self.assertEqual(list(a.regions(seq,[(0,24),(31,53)])),[b'A'*24])
        with self.assertRaises(ValueError):
            list(a.regions(seq,[(0,30),(25,40)]))

    def test_changed_checkpoint_rejected(self):
        report = {'checkpoints':{'chr22_001':{'sha256':a.shard.checksum({'spans':[]})}}}
        with self.assertRaisesRegex(ValueError,'checksum'):
            a.check_entry({'spans':[[1,100]],'sha256':report['checkpoints']['chr22_001']['sha256']},report)


if __name__ == '__main__':
    unittest.main()
