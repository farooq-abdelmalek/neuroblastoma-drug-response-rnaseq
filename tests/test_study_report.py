"""Guard the report against threshold, identity and presentation errors."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import study_report as report


def row(i,b,c):
    def effect(call):
        return dict(discovery='TRUE' if call else 'FALSE',log2FC='-1',lo95='-2',hi95='0',
                    informative='TRUE',status='tested',padj='0.03' if call else '0.21')
    return dict(symbol='Gene',gene_id='ENSG00000000001.1',a=effect(i),b=effect(b),c=effect(c),
                x={'cook_flag':'FALSE'})


class TestStudyReport(unittest.TestCase):
    def test_interaction_is_separate(self):
        counts = report.accounting([row(False,False,True),row(True,False,False),row(True,False,True)])
        self.assertEqual((counts['late_only'],counts['no_change_call'],counts['neither']),(2,1,1))
        self.assertEqual((counts['hits'],counts['lower'],counts['higher']),(2,2,0))

    def test_filtered_and_unavailable(self):
        r = row(False,False,True)
        r['a'].update(padj='NA',status='filtered')
        r['b']['informative'] = 'FALSE'
        data = report.compact(r)
        self.assertIsNone(data[2])
        self.assertEqual(data[4],[-1.,-2.,0.,None])
        self.assertEqual(data[3][-1],.03)

    def test_influence_warning(self):
        r = row(True,False,False)
        r['x'].update(cook_flag='TRUE',cook_run='SRR6127400')
        self.assertEqual(report.compact(r)[-1],'SRR6127400')

    def test_safe_gene_data(self):
        r = row(True,False,False)
        r['symbol'] = '</script>'
        encoded = report.payload([r,r])
        self.assertNotIn('<',encoded)
        self.assertEqual([x[0] for x in json.loads(encoded)],[r['symbol']]*2)

    def test_unique_title_and_no_dependencies(self):
        for html in ['<h1>A</h1><h1>B</h1>', '<h1>A</h1>6,294 17,845<script src="sample.js"></script>']:
            with self.assertRaisesRegex(ValueError,'single report title|External resource'):
                report.verify_html(html,[])

    def test_snapshot_matches(self):
        for file,pin in report.PINS.items():
            self.assertEqual(report.de.sha((report.META/file).read_bytes()),pin)
        for img in report.IMAGES:
            self.assertIn(img+'.png',(report.SRC/'study.qmd').read_text(encoding='utf8'))


if __name__=='__main__':
    unittest.main()
