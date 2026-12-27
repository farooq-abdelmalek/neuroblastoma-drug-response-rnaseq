"""Check sample-level exports independently of R, Docker and study reads."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import check_gene_qc as g


class GeneQC(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_digest_required(self):
        lock = self.root/'images.json'
        images = g.images()
        self.assertEqual(len(images),2)
        images['deseq2']['image']='deseq2:latest'
        lock.write_text(json.dumps(images))
        with patch.object(g,'LOCK',lock), self.assertRaises(ValueError):
            g.images()

    def test_wrong_order_and_nonfinite(self):
        f = self.root/'scores.tsv'
        for content in ('run\tPC1\nb\t1\na\t2\n','run\tPC1\na\tnan\nb\t2\n','run\tPC1\na\t1\na\t2\n'):
            f.write_text(content)
            with self.assertRaises(ValueError):
                g.read_table(f,['a','b'])

    def test_matrix_semantics(self):
        rows = [dict(run='a',a='1',b='0.5'),dict(run='b',a='0.5',b='1')]
        self.assertEqual(g.matrix(rows,'correlation',['a','b'])[1][0],0.5)
        with self.assertRaises(ValueError):
            g.matrix(rows,'distance',['a','b'])
        rows[1]['a']='0.7'
        with self.assertRaises(ValueError):
            g.matrix(rows,'correlation',['a','b'])

    def test_pca(self):
        rows = [{f'PC{j}':str(i) for j in range(1,6)} for i in (-1,1)]
        g.verify_pca(rows,[75,25])
        for bad in ([25,75],[50,20],[101,-1]):
            with self.assertRaises(ValueError):
                g.verify_pca(rows,bad)
        rows[0]['PC2']='0'
        with self.assertRaises(ValueError):
            g.verify_pca(rows,[75,25])

    def test_storage(self):
        with patch.object(Path,'is_mount',return_value=True), patch.object(g.q.cap,'space',return_value=37*g.q.GIB):
            with self.assertRaisesRegex(ValueError,'38 GiB'):
                g.prepare(self.root)

    def test_full_export(self):
        # Fabricated values exercise file formats and cohort joins only.
        out = self.root
        for rel in g.ARTIFACTS:
            (out/rel).parent.mkdir(exist_ok=True,parents=True)
            (out/rel).write_text('1234\n')
        (out/'inputs.json').write_text('{}')
        qc = out/'qc'
        primary = g.review.load()['reports']
        def table(path,fields,row):
            path.write_text('run\t'+fields+'\n'+''.join(k+'\t'+row(k,i)+'\n' for i,k in enumerate(g.RUNS)))
        table(out/'imported/import.tsv','estimated\tmapped\tgenes_positive',
              lambda k,i: f"{primary[k]['estimates']['sum_NumReads']}\t{primary[k]['mapping']['mapped']}\t25000")
        table(qc/'samples.tsv','coding_retained\tcoding_zero\tcoding_ge10\tcoding_positive\tlibrary_factor\ttop100_coding_pct',
              lambda k,i:'15000\t5131\t9000\t13000\t1\t17')
        (qc/'gene_filter.tsv').write_text('gene_id\tgene_type\tdecision\n'+''.join(
            f'g{i}\t'+('protein_coding\tretained' if i<15000 else 'protein_coding\tzero_after_rounding'
                       if i<20131 else 'lncRNA\tnoncoding')+'\n' for i in range(78941)))
        (qc/'variable_genes.txt').write_text(''.join(f'g{i}\n' for i in range(500)))
        (qc/'variance.tsv').write_text('component\ttop500_pct\tall_pct\n'+''.join(f'{i}\t6.25\t6.25\n' for i in range(1,17)))
        for key in ('pca500','pca_all'):
            table(qc/(key+'.tsv'),'PC1\tPC2\tPC3\tPC4\tPC5',lambda k,i:'\t'.join([str(i-7.5)]*5))
        for key in ('correlation','distance'):
            table(qc/(key+'.tsv'),'\t'.join(g.RUNS),
                  lambda k,i:'\t'.join(str(int((j==i)==(key=='correlation'))) for j in range(16)))
        with patch('builtins.print'):
            g.finish(out)
        result = json.loads((out/'review.json').read_text())
        self.assertEqual(result['runs'],g.RUNS)
        self.assertEqual(len(result['matrices']['distance']),16)


if __name__ == '__main__':
    unittest.main()
