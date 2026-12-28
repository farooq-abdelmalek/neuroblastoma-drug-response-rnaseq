"""Independent checks for the frozen map and Wald audit."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import check_de as d


class TestDE(unittest.TestCase):
    def test_freeze(self):
        info = d.reactome.audit()
        self.assertEqual(info['pairs'],160436)
        self.assertEqual(info['focus_before_intersection']['R-HSA-69481'],171)

    def test_changed_release(self):
        with self.assertRaises(ValueError):
            d.reactome.extract([b'truncated\n'])

    def test_duplicate_mapping(self):
        row='ENSG00000000001\tR-HSA-123\tA\n'
        with self.assertRaisesRegex(ValueError,'Invalid mapping'):
            d.reactome.describe(('gene_id\tpathway_id\tpathway_name\n'+row*2).encode())

    def test_bh(self):
        adj=d.bh([.01,.3,None,.02,.07,.5],6)
        self.assertIsNone(adj[2])
        for i,j in zip(adj,[.06,.45,None,.06,.14,.60]):
            if j is not None:
                self.assertAlmostEqual(i,j)
        self.assertEqual(d.bh([None,None],0),[None,None])
        self.assertEqual(d.bh([.03,.03,.01],3),[.03,.03,.03])
        with self.assertRaises(ValueError):
            d.bh([.1,.2],1)

    def test_wald(self):
        row=dict(log2FC='-1',se='.5',stat='-2',lo95='-1.97998199227',hi95='-.02001800773',
                 p='0.04550026389636',gene_id='fixture')
        self.assertEqual(d.wald(row),-1)
        for k,bad in [('stat','2'),('se','0'),('p','0.02275'),('hi95','nan')]:
            with self.assertRaises(ValueError):
                d.wald(dict(row,**{k:bad}))

    def test_filtered_distinct(self):
        row=dict(status='filtered',padj='NA',discovery='NA')
        d.check_adj([row],[None])
        with self.assertRaises(ValueError):
            d.check_adj([dict(row,discovery='FALSE')],[None])
        d.check_adj([dict(status='tested',padj='0.05',discovery='TRUE')],[.05])

    def test_tiny_p(self):
        with self.assertRaises(ValueError):
            d.check_adj([dict(status='tested',padj='0',discovery='TRUE')],[1e-80])


if __name__=='__main__':
    unittest.main()
