"""Offline tests for fragment prior isolation, validation and restart."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import fragment_quant as f


class Fragments(unittest.TestCase):
    def test_timings(self):
        timing = f.timing_review()
        self.assertAlmostEqual(timing['speedup_4_over_8'],126.93/118.02)
        self.assertEqual(timing['mapped_count_range'],[1863641]*2)

    def test_only_mean_changes(self):
        original = f.primary.load()['reports']
        for mean in f.MEANS:
            for run in f.batch.RUNS:
                rec = f.recipe(run,mean)
                args = rec['args']
                i = args.index('--fldMean')+1
                self.assertEqual(args[i],str(mean))
                args[i] = '150'
                rec['revision'] = original[run]['recipe']['revision']
                self.assertEqual(rec,original[run]['recipe'])
        self.assertEqual(f.q.ARGS[-4],'150')
        self.assertEqual(len({f.batch.BASE, f.destination(140), f.destination(190)}),3)

    def test_reject_primary(self):
        for x in (150,0,200):
            with self.assertRaises(ValueError):
                f.destination(x)
            with self.assertRaises(ValueError):
                f.recipe(f.q.RUN,x)
        with self.assertRaises(ValueError):
            f.recipe('../x',140)

    def test_options(self):
        f.check_options({'fldMean':'140','fldSD':['20']},140)
        for obj in ({'fldMean':'190','fldSD':'20'}, {'fldMean':140,'fldSD':25}, {}):
            with self.assertRaises(ValueError):
                f.check_options(obj,140)

    def test_resume(self):
        self.assertEqual(f.pending({},16),list(f.batch.RUNS))
        self.assertEqual(f.pending({f.q.RUN:1},2),list(f.batch.RUNS[1:3]))
        self.assertEqual(f.pending(dict.fromkeys(f.batch.RUNS),16),[])
        for n in (0,17):
            with self.assertRaises(ValueError):
                f.pending({},n)

    def test_trace(self):
        row = dict(name='FRAGMENT ('+f.q.RUN+')',status='COMPLETED',exit='0')
        f.check_trace([row],[f.q.RUN])
        for rows in ([],[row,row],[dict(row,exit='1')],[dict(row,status='FAILED')]):
            with self.assertRaises(ValueError):
                f.check_trace(rows,[f.q.RUN])

    def test_saved_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            data = f.recipe(f.q.RUN,140)
            folder = root/f.q.RUN
            (folder/'out').mkdir(parents=True)
            cmd = folder/'out/cmd_info.json'
            cmd.write_text('{"fldMean":"140","fldSD":"20"}')
            mock = f.batch.pilot()
            with patch.object(f.batch,'checked',return_value=mock):
                report = f.verify(folder,data,140,False)
                saved = folder/'summary.json'
                saved.write_text(json.dumps(report))
                self.assertEqual(f.verify(folder,data,140,True),report)
                saved.write_text('{}')
                with self.assertRaisesRegex(ValueError,'checkpoint'):
                    f.verify(folder,data,140,True)
                with self.assertRaisesRegex(ValueError,'fldMean'):
                    f.verify(folder,data,190,False)

    def test_session(self):
        with tempfile.TemporaryDirectory() as tmp:
            session = Path(tmp).resolve()
            plan = dict(mean=140,revision=f.q.recipe()['revision'],existing=[],jobs=[f.q.RUN])
            f.batch.write_json(session/'plan.json',plan)
            (session/'trace.tsv').write_text('name\tstatus\texit\nFRAGMENT ('+f.q.RUN+')\tCOMPLETED\t0\n')
            with patch.object(f,'inventory',return_value={f.q.RUN:f.batch.pilot()}):
                f.finish(session,140)
                report=json.loads((session/'summary.json').read_text())
                self.assertEqual(report['status'],'paused')
                self.assertEqual(report['reads'],19652946)
                with self.assertRaisesRegex(ValueError,'session'):
                    f.finish(session,190)


if __name__=='__main__':
    unittest.main()
