"""Regression checks independent of Docker and the local Salmon output directories."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import check_fragment_fit as c


def row(i,x,call):
    return dict(gene_id=str(i),log2FC=str(x),informative=str(x is not None).upper(),
                status='filtered' if call is None else 'tested',discovery=str(call).upper())


class FragmentTests(unittest.TestCase):
    def test_receipts(self):
        results = c.f.audit()
        self.assertEqual(results['140']['positive_delta'],[-159,-2])
        self.assertEqual(results['190']['positive_delta'],[519,925])
        self.assertEqual(results['190']['mapped'],316130867)

    def test_swapped_prior(self):
        data = c.f.load(140)
        data['reports'][c.RUNS[0]]['recipe']['args'][-4] = '190'
        with self.assertRaises(ValueError):
            c.f.check(data,140,c.f.primary.load()['reports'])

    def test_lost_filtered_and_unavailable(self):
        a = [row(i,v,True) for i,v in enumerate([1.,2.,3.,4.,5.])]
        b = [row(0,-1.,True),row(1,2.,None),row(2,None,None),row(3,0.,False),row(4,5.,True)]
        b[2]['status']='all_zero'
        s = c.compare(a,b)
        self.assertEqual([s[k] for k in ('losses','retained','lost_filtered','lost_untested',
                          'primary_calls_unavailable','primary_calls_reversed','primary_calls_same_sign')],
                         [3,2,1,1,1,1,2])
        self.assertEqual(s['shared'],4)
        self.assertEqual(s['max_abs_shift'],4.)
        self.assertEqual(s['largest_shift_gene'],'3')

    def test_new_calls_and_order(self):
        a = [row(i,x,False) for i,x in enumerate([3.,1.,1.])]
        b = [row(i,x,True) for i,x in enumerate([3.,1.,1.])]
        self.assertEqual(c.compare(a,b)['gains'],3)
        with self.assertRaises(ValueError):
            c.compare(a,b[::-1])

    def test_zero_and_filtered(self):
        self.assertIsNone(c.effect(row(0,None,None)))
        self.assertEqual(c.effect(row(0,0.,None)),0.)

    def test_reference_tables(self):
        records = c.review.audit()
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            # Phase 9 effects with the same zero pattern. No simulated alternate result is archived.
            for k,v in c.KEYS.items():
                c.o.write_table(path/(k+'.tsv'),[r[v] for r in records])
            c.o.write_table(path/'zeros.tsv',[{k:r['x'][k] for k in ['gene_id','baseMean',*c.o.ZEROS]}
                                              for r in records])
            c.o.write_table(path/'counts.tsv',[dict(gene_id=r['gene_id'],
                 **dict(zip(c.RUNS,[int(x>0) for x in r['v']]))) for r in records])
            c.o.write_table(path/'normalization.tsv',[dict(run=k,scale=1) for k in c.RUNS])
            (path/'outside.tsv').write_text('gene_id\ttotal\n')
            c.o.write_table(path/'summary.tsv',[dict(mean_bp=140,n=16,rank=5,residual_df=11,
                trend='parametric',retried=0,failed=0,all_zero=0,outside=0,
                filter_threshold=2.7462974686448,adjusted=14039,discoveries=6294)])
            tables,_ = c.validate_rows(path,records,140)
            for k,v in c.KEYS.items():
                s = c.compare([r[v] for r in records],tables[k])
                self.assertEqual(s['max_abs_shift'],0)
                self.assertEqual(s['losses']+s['gains'],0)
                self.assertAlmostEqual(s['spearman'],1.)
            with self.assertRaises(ValueError):
                c.validate_rows(path,records,190)


if __name__=='__main__':
    unittest.main()
