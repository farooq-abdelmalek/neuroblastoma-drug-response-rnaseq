"""Regression checks for the frozen sample QC evidence."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import review_gene_qc as review


class Review(unittest.TestCase):
    def setUp(self):
        self.a = review.load()

    def test_summary(self):
        rows = review.check(self.a)
        self.assertEqual(len(rows),16)
        treated = [r for r in rows if r['group']==('HCI2509',24)]
        rest = [r for r in rows if r not in treated]
        self.assertEqual(len(treated),4)
        self.assertGreater(min(r['top100_coding_pct'] for r in treated),
                           max(r['top100_coding_pct'] for r in rest))
        self.assertLess(max(r['coding_positive'] for r in treated),
                        min(r['coding_positive'] for r in rest))

    def test_wrong_order(self):
        self.a['scores']['pca_all'].reverse()
        with self.assertRaisesRegex(ValueError,'PCA order'):
            review.check(self.a)

    def test_inconsistent_distances(self):
        d = self.a['matrices']['distance']
        d[0][1] = d[1][0] = 50
        with self.assertRaisesRegex(ValueError,'inconsistent'):
            review.check(self.a)

    def test_bad_gene_total(self):
        self.a['imports'][0]['estimated']='123'
        with self.assertRaisesRegex(ValueError,'Import totals'):
            review.check(self.a)

    def test_wrong_version(self):
        self.a['inputs']['images']['tximport']['tag']='other'
        with self.assertRaisesRegex(ValueError,'receipt'):
            review.check(self.a)

    def test_bad_log(self):
        self.a['logs']['qc/qc.log']+='changed'
        with self.assertRaisesRegex(ValueError,'Log changed'):
            review.check(self.a)

    def test_nonfinite_correlation(self):
        self.a['matrices']['correlation'][0][1]=float('nan')
        with self.assertRaisesRegex(ValueError,'matrix shape'):
            review.check(self.a)


if __name__ == '__main__':
    unittest.main()
