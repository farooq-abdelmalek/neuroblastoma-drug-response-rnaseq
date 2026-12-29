import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import pathway_inputs as inp
from pathway_review import enrichment, check, groups


def gene(i, stat):
    key = f'ENSG{i:011d}.1'
    return dict(gene_id=key,symbol='x',a=dict(gene_id=key,stat=stat,p='.7',
                status='filtered',informative='FALSE'))


class Pathways(unittest.TestCase):
    def setUp(self):
        self.ranking = {g:(i,s) for i,(g,s) in enumerate(zip('abcdef',[5,3,1,-1,-3,-5]))}
        self.sets = {'first':set('ab'),'last':set('ef')}
        self.rows = [dict(pathway='first',size=2,ES=1,NES=2,pval=.02,padj=.04,
                          leadingEdge='a,b',log2err=.2),
                     dict(pathway='last',size=2,ES=-1,NES=-2,pval=.04,padj=.04,
                          leadingEdge='f,e',log2err='NA')]

    def test_tied_filtered_and_flagged(self):
        rows = inp.rank([gene(2,-2),gene(1,-2),gene(3,1)])
        self.assertEqual([x[0][-1] for x in rows],['3','1','2'])
        self.assertEqual(rows[1][-2:],('filtered','FALSE'))

    def test_invalid_inputs(self):
        for key in ('stat','p','gene_id'):
            g = gene(1,1)
            g['a'][key] = 'nan'
            with self.assertRaises(ValueError):
                inp.rank([g])

    def test_collision(self):
        g = gene(1,1)
        g['gene_id'] = g['a']['gene_id'] = 'ENSG00000000001.2'
        with self.assertRaises(ValueError):
            inp.rank([g,gene(1,1)])

    def test_boundaries(self):
        self.assertEqual(list(map(inp.size_class,[14,15,500,501])),
                         ['small','eligible','eligible','large'])

    def test_two_sides_and_bh(self):
        check(self.rows,self.sets,self.ranking)
        self.assertEqual(enrichment(self.ranking,set('ae')),(.625,['a']))
        self.assertEqual(enrichment(self.ranking,set('bf')),(-.625,['f']))

    def test_corruption(self):
        for k,bad in [('ES',.9),('NES',-2),('padj',.02),('pathway','last'),
                      ('leadingEdge','b,a'),('pval',0),('size',3),('log2err',-1)]:
            with self.assertRaises(ValueError):
                check([dict(self.rows[0],**{k:bad}),self.rows[1]],self.sets,self.ranking)

    def test_group_only_after_correction(self):
        extra = [dict(self.rows[0],pathway='parent',leadingEdge='b,c,d,e'),
                 dict(self.rows[0],pathway='sibling',leadingEdge='a,b,c'),
                 dict(self.rows[0],pathway='weak',padj=.051)]
        tree = dict(first={'parent'},parent=set(),last=set(),sibling=set())
        components,links = groups(self.rows+extra,tree)
        self.assertEqual(len(links),2)
        self.assertEqual(components,dict(first='first',parent='first',sibling='first',last='last'))

    def test_hierarchy_and_lock(self):
        lock = json.loads(inp.LOCK.read_bytes())
        self.assertEqual(lock['hierarchy_sha256'],inp.de.sha(inp.REL.read_bytes()))
        self.assertTrue(inp.react.FOCUS.keys()<=inp.ancestors().keys())
        self.assertEqual(lock['image'],inp.IMAGE.read_text().strip())
        self.assertEqual(lock['sizes']['eligible'],1403)
        self.assertEqual(lock['genes'],17845)


if __name__=='__main__':
    unittest.main()
