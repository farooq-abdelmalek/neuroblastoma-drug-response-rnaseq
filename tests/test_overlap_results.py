"""Offline checks for the overlap figure and its two archived inputs."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import overlap_results as overlap


class OverlapResultsTests(unittest.TestCase):
    def setUp(self):
        self.text = overlap.LOG.read_text(encoding='utf-8')
        self.totals = dict(t=1688, d=4908, u=2488)

    def test_archived_evidence_and_sparse_cells(self):
        self.assertEqual(overlap.verified(), [dict(t=1688, d=0, u=1074),
                                              dict(t=0, d=4908, u=1414)])

    def test_incomplete(self):
        with self.assertRaisesRegex(ValueError, 'Incomplete'):
            overlap.reconcile(self.text.replace(overlap.END, ''), self.totals)

    def test_reclassified_outcome(self):
        with self.assertRaisesRegex(ValueError, 'differ'):
            overlap.reconcile(self.text, dict(t=1687, d=4909, u=2488))

    def test_negative_cell_with_correct_column_sum(self):
        bad = self.text.replace('1074', '-1').replace('1414', '2489')
        with self.assertRaisesRegex(ValueError, 'Invalid'):
            overlap.reconcile(bad, self.totals)


if __name__ == '__main__':
    unittest.main()
