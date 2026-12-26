"""Synthetic fixtures for the paired Phase 6 challenge."""
from pathlib import Path
import json
import random
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import validate_decoys as v


class ChallengeTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)
        self.path=self.folder/'status.txt'

    def test_mask_and_minimum(self):
        self.assertEqual(list(v.intervals(b'A'*23+b'N'+b'C'*22,[(0,46)])),[(0,23)])
        with self.assertRaises(ValueError):
            list(v.intervals(b'A'*70,[(0,41),(32,60)]))

    def test_strata_and_union(self):
        seq=b'A'*300+b'N'+b'A'*30
        labels,both=v.membership(seq,[(50,200),(301,331)],[(150,250)])
        self.assertEqual(labels,b'\0'*50+b'1'*100+b'3'*50+b'2'*50+b'\0'*50+b'x'+b'1'*30)
        self.assertEqual(both,[(50,250),(301,331)])

    def test_start_positions(self):
        self.assertEqual(v.positions([(0,49),(50,100),(110,162)],12,random.Random(1)),
                         (4,[50,110,111,112]))
        n,starts=v.positions([(9,1000)],20,random.Random(2))
        self.assertEqual((n,len(set(starts))),(942,20))
        self.assertTrue(all(9<=i<=950 for i in starts))

    def test_opposite_strand_and_gaps(self):
        self.assertEqual(v.present({b'A'*50},[b'T'*50]),{b'A'*50})
        self.assertFalse(v.present({b'A'*50},[b'T'*25,b'T'*25,b'A'*25+b'N'+b'A'*25]))

    def test_panel_is_paired_and_deterministic(self):
        seq=b'A'*50+b'C'*50+b'G'*50+b'T'*50
        groups,_=v.membership(seq,[(50,150)],[(100,200)])
        tx=[('tx',b'A'*50),('missing',b'N'*60)]
        reads,design=v.panel(seq,groups,tx,1)
        self.assertEqual((reads,design),v.panel(seq,groups,tx,1))
        self.assertEqual(design['transcripts_skipped'],1)
        self.assertEqual(len(reads),10)
        for group in (*v.STRATA,'transcript'):
            part={g.split('/')[1]:s for g,s in reads if g.split('/')[0]==group}
            self.assertEqual(sum(a!=b for a,b in zip(part['clean'],part['one_sub'])),1)
        self.assertEqual(sum(g.endswith('ambiguous') for g,s in reads),6)
        self.assertEqual(sum(g.endswith('distinct') for g,s in reads),4)

    def test_status_reconciliation(self):
        self.path.write_text('r2 d\nr0 u\n')
        meta=dict(num_processed=3,num_mapped=1,num_decoy_fragments=1)
        self.assertEqual(v.outcomes(self.path,meta,3),['u','t','d'])
        for bad in ['r0 d\nr0 u','r0 u','r0 u\nr3 d','r0 u\nr1 x','no u\nr1 d','']:
            self.path.write_text(bad)
            with self.assertRaises(ValueError):
                v.outcomes(self.path,meta,3)

    def test_paired_transitions(self):
        readings=[('g',b'A'*50)]*2
        flags=dict(baseline=['t','u'],mashmap=['d','u'],minimap=['t','d'],union=['d','d'])
        self.assertEqual(v.summarize(readings,flags),{'g':{'tdtd':1,'uudd':1}})
        flags['baseline'].pop()
        with self.assertRaises(ValueError):
            v.summarize(readings,flags)

    def test_matched_panel_and_mock_salmon(self):
        reads=[('test',b'A'*50),('test',b'C'*50)]
        v.write_reads(self.path,reads)
        ev=dict(arms={},panel_sha256=v.core.hash_file(self.path,'sha256'))
        def fake(folder,step,tool,args,evidence):
            self.assertEqual(tool,'salmon')
            if args[0]=='index':
                self.assertIn('--keepDuplicates',args)
                self.assertEqual('--decoys' in args,step.startswith('mashmap'))
                return
            self.assertIn('--writeUnmappedNames',args)
            aux=folder/'out/aux_info'
            aux.mkdir(parents=True)
            test=step.startswith('mashmap')
            (aux/'unmapped_names.txt').write_text('r0 d\n' if test else 'r0 u\n')
            (aux/'meta_info.json').write_text(json.dumps(dict(num_decoy_targets=int(test),
                num_processed=2,num_mapped=1,num_decoy_fragments=int(test))))
            (aux.parent/'quant.sf').write_text('Name\tNumReads\ntx\t1\n')
        with patch.object(v.pilot,'run',side_effect=fake):
            for name,spans,flag in [('baseline',[],'u'),('mashmap',[(0,90)],'d')]:
                folder=self.folder/name
                folder.mkdir()
                got=v.run_arm(folder,name,[('tx',b'C'*510)],b'A'*100,spans,reads,ev)
                self.assertEqual(got,[flag,'t'])


if __name__=='__main__':
    unittest.main()
