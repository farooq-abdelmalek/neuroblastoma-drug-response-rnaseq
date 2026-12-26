"""Reference-only alignment checks independent of Docker."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch, MagicMock

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import compare_chr22 as c


class CompareTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.file = Path(tmp.name)/'hits.paf'

    def test_overlap_provenance(self):
        data = json.loads((c.pilot.META/'chr22_overlap.json').read_text())
        previous = json.loads((c.pilot.META/'chr22_batch01.json').read_text())
        self.assertEqual(data['checkpoint'], previous['checkpoints']['chr22_001']['sha256'])
        self.assertEqual(data['transcripts'], previous['verified_queries'])
        self.assertEqual([r['length'] for r in data['overlap']], [23,50])
        for r in data['overlap']:
            self.assertEqual(r['transcripts_with_match']+r['transcripts_without_match'],data['transcripts'])
        self.assertLessEqual(data['overlap'][1]['transcripts_with_match'],data['overlap'][0]['transcripts_with_match'])

    def test_gap_and_substitution(self):
        self.assertEqual(c.replay(b'AACGAT',b'AATGCT','2=1X1=1I1D1='),(4,7,2))

    def test_bad_alignments(self):
        for cigar in ['2=','2X','1=2M','1=1Xfoo','3=','1I1=']:
            with self.assertRaises(ValueError):
                c.replay(b'AC',b'AT',cigar)

    def test_negative_strand_unique_ids(self):
        line='q\t500\t0\t500\t-\tchr22\t510\t5\t505\t500\t500\t60\tcg:Z:500=\n'
        self.file.write_text(line*2)
        stats, spans = c.inspect(self.file,'chr22',b'A'*510,{'q':b'T'*500})
        self.assertEqual(spans,[(5,505)])
        self.assertEqual(stats['aligned_exact_50'],1)
        self.assertEqual(stats['passing_records'],2)
        self.assertEqual(stats['seeded_bases'],500)

    def test_mask_and_malformed_hits(self):
        line='q\t500\t0\t500\t+\tchr22\t500\t0\t500\t500\t500\t60\tcg:Z:500=\n'
        self.file.write_text(line)
        stats, spans = c.inspect(self.file,'chr22',b'N'+b'A'*499,{'q':b'A'*500})
        self.assertEqual(stats['ambiguous_records_skipped'],1)
        self.assertFalse(spans)
        for bad in [line.replace('cg:','xx:'),line.replace('chr22','chr1'),
                    line.replace('500\t60','499\t60'),line.replace('0\t500\t+','0\t501\t+')]:
            self.file.write_text(bad)
            with self.assertRaises(ValueError):
                c.inspect(self.file,'chr22',b'A'*500,{'q':b'A'*500})

    def test_synthetic_near_match(self):
        tx,genomic=c.pilot.fixture()
        cigar='24=1X'+'49=1X'*159+'25='
        self.file.write_text('similar1\t8000\t0\t8000\t+\ttest_region\t8000\t0\t8000\t7840\t8000\t60\tcg:Z:'+cigar+'\n')
        stats,spans=c.inspect(self.file,'test_region',genomic.encode(),{'similar1':tx['similar1'].encode()},True)
        self.assertEqual(stats['aligned_exact_23'],1)
        self.assertEqual(stats['aligned_exact_50'],0)
        self.assertEqual(spans,[(0,8000)])

    def test_short_and_low_identity(self):
        self.file.write_text('q\t500\t0\t500\t+\tchr22\t500\t0\t500\t399\t500\t60\tcg:Z:399=101X\n'
                             'q\t500\t0\t399\t+\tchr22\t500\t0\t399\t399\t399\t60\tcg:Z:399=\n')
        stats, spans = c.inspect(self.file,'chr22',b'A'*500,{'q':b'A'*399+b'C'*101})
        self.assertEqual(stats['passing_records'],0)
        self.assertFalse(spans)

    @patch.object(c.os,'getuid',return_value=1000,create=True)
    @patch.object(c.os,'getgid',return_value=1000,create=True)
    @patch.object(c.subprocess,'Popen')
    def test_limits_and_log(self,popen,gid,uid):
        popen.return_value = MagicMock(returncode=0)
        popen.return_value.communicate.return_value=('2.28-r1209\nmapped 3 sequences\nmapped 1 sequences\nPEAK=1234\n',None)
        ev={'steps':{}}
        c.execute(self.file.parent,'fixture',ev)
        self.assertEqual(ev['steps']['fixture']['input_queries'],4)
        cmd=popen.call_args.args[0]
        self.assertIn(c.IMAGE,cmd)
        self.assertIn('--memory=8g',cmd)
        self.assertIn('--cpus=4',cmd)
        self.assertIn('--memory-swap=8g',cmd)
        self.assertEqual(cmd[cmd.index('--network')+1],'none')
        self.assertIn('--eqx',cmd)
        self.assertIn('-c',cmd)


if __name__=='__main__':
    unittest.main()
