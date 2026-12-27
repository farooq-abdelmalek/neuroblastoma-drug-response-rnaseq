"""Offline checks for pilot reuse, per-sample inputs, checkpointing and batch review."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import quant_batch as b

q = b.q


class BatchTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.pilot = b.pilot()

    def test_pilot_evidence(self):
        m = self.pilot['mapping']
        self.assertEqual((m['processed'], m['mapped'], m['decoy'], m['remaining']),
                         (19652946, 18257485, 44073, 1351388))
        self.assertEqual(self.pilot['estimates']['positive_estimates'], 101989)

    def test_recipe_uniformity(self):
        recipes = [q.recipe(run) for run in b.RUNS]
        self.assertEqual(len({r['fastq_sha256'] for r in recipes}), 16)
        self.assertEqual(len({r['gsm'] for r in recipes}), 16)
        self.assertEqual(sum(r['reads'] for r in recipes), 340194313)
        for r in recipes:
            self.assertEqual(r['args'][6], q.mounts(r['run'])[1][1])
            self.assertEqual(q.mounts(r['run'])[1][0].name, r['run'] + '.fastq.gz')
            r['args'][6] = q.ARGS[6]
            self.assertEqual(r['args'], self.pilot['recipe']['args'])
        with self.assertRaises(ValueError):
            q.mounts('../not-a-run')

    def test_resume_and_limit(self):
        done = dict.fromkeys((q.RUN, b.RUNS[3]))
        self.assertEqual(b.pending(done, 3), [b.RUNS[i] for i in (1, 2, 4)])
        self.assertEqual(b.pending(dict.fromkeys(b.RUNS), 15), [])
        with self.assertRaises(ValueError):
            b.pending({}, 15)
        with self.assertRaises(ValueError):
            b.pending(done, 0)
        with self.assertRaises(ValueError):
            b.task(q.RUN)

    def test_format_conflict(self):
        self.pilot['mapping']['inferred'] = 'SR'
        with self.assertRaisesRegex(ValueError, 'strand conflict'):
            b.require_consistent(self.pilot)

    def test_wrong_input(self):
        self.pilot['format']['read_files'] = '[ /inputs/another.fastq.gz ]'
        with self.assertRaisesRegex(ValueError, 'another FASTQ'):
            b.check_counts(self.pilot)

    def test_count_loss(self):
        self.pilot['estimates']['sum_NumReads'] -= 500
        with self.assertRaisesRegex(ValueError, 'count total'):
            b.check_counts(self.pilot)

    def test_orientation_balance(self):
        self.pilot['format']['SF'] = 1
        with self.assertRaisesRegex(ValueError, 'balance'):
            b.check_counts(self.pilot)

    def test_pilot_import(self):
        base = self.root / 'quant_primary'
        base.mkdir()
        source = self.root / 'quant_pilot/run.fixture'
        folder = source / q.RUN
        (folder / 'out/aux_info').mkdir(parents=True)
        (source / 'summary.json').write_bytes(b.ARCHIVE.read_bytes())
        (folder / 'run.json').write_text('{}')
        for f in q.FILES:
            (folder / 'out' / f).write_text('test')
        with patch.object(b, 'RESULTS', self.root), patch.object(b, 'BASE', base), \
             patch.object(b, 'checked', return_value=self.pilot) as check:
            b.import_pilot(self.pilot)
            check.reset_mock()
            b.import_pilot(self.pilot)
            check.assert_called_once_with(base/q.RUN, self.pilot['recipe'])
            self.assertTrue((folder / 'out/quant.sf').exists())
            self.assertEqual((base/q.RUN/'out/quant.sf').read_text(), 'test')

    def test_changed_checkpoint(self):
        (self.root / 'summary.json').write_text('{}')
        with patch.object(b, 'checked', return_value=self.pilot), self.assertRaisesRegex(ValueError, 'changed'):
            b.saved(self.root, self.pilot['recipe'])

    def test_concentration(self):
        path = self.root / 'quant.sf'
        path.write_text('Name\tNumReads\n' + ''.join(f't{i}\t0.5\n' for i in range(200)))
        self.assertEqual(b.concentration(path, 100), dict(top_10_percent=5, top_100_percent=50))

    def test_finish_requires_requested_set(self):
        b.write_json(self.root / 'expected.json', list(b.RUNS))
        with patch.object(b, 'inventory', return_value={q.RUN: self.pilot}), self.assertRaises(ValueError):
            b.finish(self.root)
        self.assertFalse((self.root / 'summary.json').exists())
        reports = {r: {'mapping': {'processed': f['fastq']['reads']}, 'estimates': {'sum_NumReads': 1}}
                   for r, f in q.qc_check.records().items()}
        with patch.object(b, 'inventory', return_value=reports), patch('builtins.print'), \
                patch.object(b, 'concentration', return_value={}):
            b.finish(self.root)
        summary = json.loads((self.root / 'summary.json').read_text())
        self.assertEqual(summary['processed'], 340194313)
        self.assertEqual(summary['status'], 'primary_verified_pending_review')


if __name__ == '__main__':
    unittest.main()
