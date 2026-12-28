"""Check omission arithmetic and replay the Phase 9 gate without DESeq2."""
from pathlib import Path
import tempfile
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import check_omission as o


class TestOmission(unittest.TestCase):
    def test_fragment_budget(self):
        plan=o.fragment_plan()
        self.assertEqual((plan['tasks'],plan['projected_mapper_hours']),(32,6.55))

    def test_tied_ranks(self):
        self.assertEqual(o.ranks([4,1,1,3]),[4,1.5,1.5,3])
        stats=o.shared_stats([0,2,2,None,4],[4,2,2,0,0])
        self.assertAlmostEqual(stats['spearman'],-1)
        self.assertEqual(stats['shared'],4)

    def test_maximum_and_sign(self):
        stats=o.changes(1.,{'a':0.,'b':None,'c':-2.,'d':1.})
        self.assertEqual(stats['reversal_runs'],'c')
        self.assertEqual(stats['missing_runs'],'b')
        self.assertEqual(stats['largest_shift_run'],'c')
        self.assertEqual(stats['max_abs_shift'],3.)
        self.assertEqual(stats['shared'],3)

    def test_no_invented_zeroes(self):
        for original,refits in [(None,{'a':.5}),(1.,{'a':None})]:
            stats=o.changes(original,refits)
            self.assertEqual(stats['shared'],0)
            for k in ('minimum','maximum','max_abs_shift','reversals'):
                self.assertEqual(stats[k],'NA')

    def test_position(self):
        v=[0]*16
        v[0]=1
        self.assertEqual(o.empty_groups(v,None),[True,False,True,True])
        self.assertTrue(all(o.empty_groups(v,0)))

    def test_all_zero_after_omission(self):
        with tempfile.TemporaryDirectory() as tmp:
            t=Path(tmp)
            row={'gene_id':'a','v':[2]+[0]*15}
            o.write_table(t/'summary.tsv',[dict(omitted=o.RUNS[0],n=15,rank=5,residual_df=10,
                trend='parametric',retried=0,failed=0,all_zero=1,filter_threshold=0,adjusted=0,discoveries=0)])
            o.write_table(t/'normalization.tsv',[dict(run=k,scale=1) for k in o.RUNS[1:]])
            o.write_table(t/'zeros.tsv',[dict(gene_id='a',baseMean=0,**dict.fromkeys(o.ZEROS,'TRUE'))])
            for k in o.KEYS:
                o.write_table(t/(k+'.tsv'),[dict(gene_id='a',status='all_zero',log2FC='NA',p='NA')])
            model,_=o.check_fit(t,[row],o.RUNS[0])
            self.assertEqual(model['interaction'],[None])
            o.write_table(t/'h4.tsv',[dict(gene_id='a',status='all_zero',log2FC='0',p='NA')])
            with self.assertRaisesRegex(ValueError,'unavailable'):
                o.check_fit(t,[row],o.RUNS[0])

    def test_original_gate_and_sparse_genes(self):
        records=o.review.audit()
        data=o.review.restore()
        self.assertEqual(sum(sum(n>0 for n in r['v'])==1 for r in records),635)
        hits=[r for r in records if o.review.hit(r)]
        sparse=[r['symbol'] for r in hits if any(
                sum(r['v'][j]>0 for g in o.GROUPS[k:k+2] for j in g)==1 for k in (0,2))]
        self.assertEqual(sparse,['H3C15'])
        with tempfile.TemporaryDirectory() as tmp:
            t=Path(tmp)
            for k in o.KEYS:
                (t/(k+'.tsv')).write_bytes(data['fit/'+k+'.tsv'])
            o.write_table(t/'normalization.tsv',[dict(run=r,scale=1) for r in o.RUNS])
            o.write_table(t/'zeros.tsv',[dict(gene_id=r['gene_id'],baseMean=r['x']['baseMean'],
                                              **{k:r['x'][k] for k in o.ZEROS}) for r in records])
            meta,=o.review.rows(data['fit/summary.tsv'])
            o.write_table(t/'summary.tsv',[dict(omitted='full',n=16,rank=5,residual_df=11,
                trend=meta['trend'],retried=0,failed=0,all_zero=0,filter_threshold=meta['filter_threshold'],
                adjusted=meta['primary_tested'],discoveries=meta['primary_discoveries'])])
            model,_=o.check_fit(t,records,'full')
            self.assertEqual(model['interaction'].count(None),978)
            records[0]['a']['log2FC']='99'
            with self.assertRaisesRegex(ValueError,'Full model differs'):
                o.check_fit(t,records,'full')


if __name__=='__main__':
    unittest.main()
