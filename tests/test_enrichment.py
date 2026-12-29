"""Regression checks against the archived Phase 11 results."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import review_enrichment as er


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = er.read(er.DIR/'results.tsv')
        cls.summary = json.loads((er.DIR/'summary.json').read_bytes())

    def test_hashes(self):
        manifest = json.loads((er.DIR/'audit.json').read_bytes())['hashes']
        for k in er.PUBLIC:
            self.assertEqual(er.de.sha((er.DIR/k).read_bytes()),manifest[k])

    def test_significant(self):
        sig = [r for r in self.rows if float(r['padj'])<=.05]
        self.assertEqual((len(self.rows),len(sig)),(1403,415))
        self.assertEqual(sum(float(r['NES'])>0 for r in sig),389)
        self.assertEqual(sum(float(r['NES'])<0 for r in sig),26)
        self.assertFalse(any(int(r['flagged_n']) for r in sig))

    def test_components(self):
        counts = er.Counter(r['component'] for r in self.rows if r['component'])
        self.assertEqual((len(counts),max(counts.values())),(47,296))
        focus = [r for r in self.rows if r['pathway'] in er.FOCUS]
        self.assertEqual(len(focus),2)
        self.assertEqual(focus[0]['component'],focus[1]['component'])
        self.assertFalse(any({r['first'],r['second']}==set(er.FOCUS)
                             for r in er.read(er.DIR/'links.tsv')))

    def test_focal_genes(self):
        records = er.read(er.DIR/'focal.tsv')
        self.assertEqual(len(records),186)
        edges = [{r['gene_id'] for r in records if r[k]=='1'} for k in ('G2M','TP53_set')]
        self.assertEqual(len(edges[0]&edges[1]),16)
        for k,edge in zip(er.FOCUS,edges):
            r, = [r for r in self.rows if r['pathway']==k]
            self.assertEqual(set(r['leadingEdge'].split(',')),edge)
            self.assertLess(float(r['padj']),.001)
            self.assertGreater(float(r['NES']),0)
            peak = self.summary['peaks'][k]
            self.assertAlmostEqual(float(r['ES']),peak['reverse_tie_ES'],places=11)
            self.assertEqual(peak['edge_symmetric_difference'],0)
        for r in records:
            self.assertAlmostEqual(float(r['h24'])-float(r['h4']),float(r['interaction']),places=10)
        example, = [r for r in records if r['symbol']=='CDK2']
        self.assertEqual([round(2**float(example[k]),2) for k in ('h4','h24')],[.71,.98])
        self.assertTrue(float(example['q4'])<.05<float(example['q24']))


if __name__=='__main__':
    unittest.main()
