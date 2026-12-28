"""Verify the frozen differential results and fail closed on changed inputs."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import review_de as review


class TestArchivedDE(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = review.audit()
        cls.hits = [r for r in cls.data if review.hit(r)]

    def test_signed_counts(self):
        for key,n,positive in [('a',6294,3153),('b',3023,1506),('c',7930,3949)]:
            found = [r for r in self.data if review.hit(r,key)]
            self.assertEqual(len(found),n)
            self.assertEqual(sum(float(r[key]['log2FC'])>0 for r in found),positive)

    def test_secondary_overlap(self):
        for b,c,n,h,f in [(1,1,2220,1382,1),(1,0,803,429,4),
                          (0,1,5710,4239,26),(0,0,9112,244,3775)]:
            group = [r for r in self.data if review.hit(r,'b')==b and review.hit(r,'c')==c]
            self.assertEqual((len(group),sum(map(review.hit,group)),
                              sum(r['a']['discovery']=='NA' for r in group)),(n,h,f))

    def test_influence_and_sparse_groups(self):
        flags = [r for r in self.data if r['x']['cook_flag']=='TRUE']
        self.assertEqual(len(flags),14)
        self.assertEqual([(r['symbol'],r['x']['cook_run']) for r in flags if review.hit(r)],
                         [('KLF5','SRR6127400')])
        self.assertTrue(all(r['a']['informative']=='TRUE' for r in self.hits))
        self.assertEqual(sum(any(v=='TRUE' for k,v in r['x'].items() if k.startswith('zero_'))
                             for r in self.hits),16)

    def test_direction(self):
        for gene,early,late in [('MYCN',.814,.591),('CDKN1A',.614,.845)]:
            r, = [r for r in self.hits if r['symbol']==gene]
            for k,val in [('b',early),('c',late),('a',late/early)]:
                self.assertAlmostEqual(2**float(r[k]['log2FC']),val,delta=.001)

    def test_changed_contrast(self):
        content = review.restore()
        content['fit/contrasts.tsv'] = content['fit/contrasts.tsv'].replace(
            b'time24.drugHCI2509\t1\t0\t1',b'time24.drugHCI2509\t1\t0\t0')
        with self.assertRaisesRegex(ValueError,'Wrong contrast'):
            review.check_design(content)
        with self.assertRaisesRegex(ValueError,'Changed result'):
            review.verify_bytes(content)

    def test_changed_counts(self):
        r = self.data[0]
        counts = dict(gene_id=r['gene_id'],**dict(zip(review.d.qc.g.RUNS,r['v'])))
        review.check_counts(counts,r['x'])
        counts[review.d.qc.g.RUNS[0]] = -1
        with self.assertRaisesRegex(ValueError,'Inconsistent normalized mean'):
            review.check_counts(counts,r['x'])

    def test_export(self):
        with tempfile.TemporaryDirectory() as folder:
            dest = Path(folder)/'toy.tsv'
            review.export([self.hits[0],next(r for r in self.data if not review.hit(r))],dest)
            first,second = review.rows(dest.read_bytes())
            self.assertEqual(first['gene_id'],self.hits[0]['gene_id'])
            self.assertEqual(first['interaction_discovery'],'TRUE')
            self.assertNotEqual(second['interaction_discovery'],'TRUE')
            dest.write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError,'Refusing'):
                review.export(self.hits[:2],dest)


if __name__=='__main__':
    unittest.main()
