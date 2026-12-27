"""Offline pilot checks with miniature Salmon outputs. No biological files required."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import quant_pilot as q


class QuantPilotTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.tsv = self.root / 'quant.sf'
        self.header = 'Name\tLength\tEffectiveLength\tTPM\tNumReads\n'
        self.lines = 'a.1\t200\t51.1\t500000\t30.25\nb.1\t200\t51.1\t500000\t30.75\n'
        self.sizes = {'a.1': 200, 'b.1': 200}
        self.meta = dict(salmon_version='1.12.0', num_libraries=1, library_types=['U'],
                         num_processed=100, num_mapped=61, num_decoy_fragments=15,
                         percent_mapped=61, num_decoy_targets=2)
        self.lib = dict(expected_format='U', num_compatible_fragments=60,
                        num_assigned_fragments=61, compatible_fragment_ratio=60/61,
                        strand_mapping_bias=0.49, SF=115, SR=121)

    def test_frozen_recipe(self):
        data = q.recipe()
        self.assertEqual((data['run'], data['reads']), ('SRR6127388', 19652946))
        self.assertEqual(data['args'][3:7], ['-l', 'A', '-r', '/inputs/SRR6127388.fastq.gz'])
        self.assertEqual(data['args'][-5:], ['--fldMean', '150', '--fldSD', '20', '--validateMappings'])
        self.assertNotEqual(q.fingerprint(data), q.fingerprint(dict(data, reads=1)))

    @patch.object(q.cap.os, 'getuid', return_value=1000, create=True)
    @patch.object(q.cap.os, 'getgid', return_value=1000, create=True)
    def test_isolated_mounts(self, *_):
        self.tsv.write_text('fixture')
        mounts = ((self.tsv, '/inputs/x'), (self.root, '/inputs/idx'))
        cmd = q.cap.create_command(self.root, q.ARGS, mounts)
        self.assertEqual([i for i in cmd if i.endswith(',readonly')],
                         [f'type=bind,src={p},dst={d},readonly' for p, d in mounts])
        self.assertEqual(cmd[cmd.index('--network') + 1], 'none')
        for opt in ('--memory=8g', '--memory-swap=8g', '--cpus=4', '--pull=never'):
            self.assertIn(opt, cmd)
        with self.assertRaises(ValueError):
            q.cap.create_command(self.root, q.ARGS, [(self.tsv, '/inputs/../x')])

    @patch.object(q.cap, 'space', return_value=35*q.GIB)
    @patch.object(Path, 'is_mount', return_value=True)
    def test_storage(self, *_):
        with self.assertRaisesRegex(ValueError, '36 GiB'):
            q.verify_inputs({})

    def test_read_accounting(self):
        result = q.metrics(self.meta, self.lib, 100, 2)
        self.assertEqual(result['remaining'], 24)
        self.assertEqual(result['compatible_percent'], 98.3607)

    def test_invalid_metadata(self):
        for changed in [dict(library_types=['SR']), dict(num_processed=99),
                        dict(num_decoy_fragments=40), dict(percent_mapped=60),
                        dict(num_decoy_targets=1), dict(quant_errors=['error'])]:
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                q.metrics({**self.meta, **changed}, self.lib, 100, 2)

    def test_invalid_compatibility(self):
        for changed in [dict(expected_format='A'), dict(compatible_fragment_ratio=1.0),
                        dict(num_compatible_fragments=62), dict(strand_mapping_bias=float('nan'))]:
            with self.subTest(changed=changed), self.assertRaises(ValueError):
                q.metrics(self.meta, {**self.lib, **changed}, 100, 2)

    def test_fractional_estimates(self):
        self.tsv.write_text(self.header + self.lines)
        self.assertEqual(q.estimates(self.tsv, self.sizes)['sum_NumReads'], 61.0)

    def test_invalid_estimates(self):
        for old, new in [('b.1', 'a.1'), ('a.1', 'a'), ('200', '101'), ('51.1', '0'),
                         ('500000', '0'), ('30.25', '-1'), ('30.75', 'nan')]:
            self.tsv.write_text(self.header + self.lines.replace(old, new))
            with self.subTest(change=new), self.assertRaises(ValueError):
                q.estimates(self.tsv, self.sizes)
        self.tsv.write_text(self.header + self.lines.splitlines()[0])
        with self.assertRaisesRegex(ValueError, 'Missing'):
            q.estimates(self.tsv, self.sizes)

    def test_run_review_and_cache_corruption(self):
        folder = self.root / q.RUN
        def fake(work, step, args, report, deadline, *, readonly, scratch):
            self.assertEqual(readonly, q.MOUNTS)
            self.assertEqual(scratch, 2*q.GIB)
            report['steps'][step] = dict(command=['salmon', *args], exit_code=0, oom_killed=False,
                                         peak_bytes=1234, max_observed_scratch=4000, seconds=4)
            out = work / 'out'
            (out / 'aux_info').mkdir(parents=True)
            (out / 'quant.sf').write_text(self.header + self.lines)
            (out / 'aux_info/meta_info.json').write_text(json.dumps(self.meta))
            (out / 'lib_format_counts.json').write_text(json.dumps(self.lib))
            (out / 'cmd_info.json').write_text('{}')
        data = dict(reads=100)
        with patch.object(q.cap, 'bounded', side_effect=fake):
            q.run(folder, data)
        with patch.object(q.audit.g, 'load', return_value=dict(targets=dict(indexed_decoys=2, expected=2))), \
             patch.object(q.b.v.shard, 'query_lengths', return_value=self.sizes):
            self.assertEqual(q.review(folder, data)['status'], 'pilot_verified_pending_review')
        (folder / 'out/quant.sf').write_text('corrupt')
        with self.assertRaisesRegex(ValueError, 'checksum'):
            q.review(folder, data)


if __name__ == '__main__':
    unittest.main()
