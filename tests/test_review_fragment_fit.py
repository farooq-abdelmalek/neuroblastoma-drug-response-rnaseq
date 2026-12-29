"""Regression tests for the joint sensitivity summaries."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import review_fragment_fit as r


class ReviewTests(unittest.TestCase):
    def test_archived_tables(self):
        content,files = r.stored()
        stats = r.audit(content,files)
        self.assertEqual(stats,r.json.loads((r.DEST/'overlap.json').read_text()))
        for k,expected in [('interaction',(6294,5787,6291)),('h4',(3023,2666,3019)),
                           ('h24',(7930,7514,7926))]:
            s = stats[k]
            self.assertEqual((s['primary'],s['both'],s['same_sign_both']),expected)
            self.assertEqual(s['called_same_sign_both'],s['both'])
        self.assertEqual(stats['interaction']['reversals'],
            {'140':['ENSG00000120925.18'],'190':['ENSG00000158427.17','ENSG00000170004.20']})

    def test_bad_receipt(self):
        with self.assertRaises(ValueError):
            r.audit(b'{}',{})

    def test_missing_table(self):
        content = (r.DEST/'summary.json').read_bytes()
        with self.assertRaises(ValueError):
            r.audit(content,{})

    def test_threshold_and_sign_are_distinct(self):
        a = dict(discovery_150='TRUE',discovery_140='TRUE',discovery_190='NA',
                 informative_150='TRUE',informative_140='TRUE',informative_190='TRUE',
                 log2FC_150='1',log2FC_140='1',log2FC_190='0.5',
                 reversal_140='FALSE',reversal_190='FALSE',gene_id='a')
        b = dict(a,discovery_140='FALSE',log2FC_190='NA',informative_190='NA',gene_id='b')
        s = r.overlap([a,b,dict(a,discovery_150='FALSE',gene_id='c')])
        self.assertEqual([s[k] for k in ('primary','both','only_140','neither','same_sign_both')],[2,0,1,1,1])


if __name__=='__main__':
    unittest.main()
