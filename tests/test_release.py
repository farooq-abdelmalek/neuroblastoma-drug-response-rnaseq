"""Check the entry points a reader will actually use."""
import re
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))


class ReleaseTests(unittest.TestCase):
    def test_internal_links(self):
        for page in [ROOT/'README.md',*ROOT.glob('docs/**/*.md'),*ROOT.glob('metadata/**/*.md')]:
            for target in re.findall(r'\]\(([^)]+)\)',page.read_text(encoding='utf8')):
                if target.startswith(('https://','http://','#','mailto:')):
                    continue
                path = (page.parent/target.partition('#')[0]).resolve()
                self.assertTrue(path.is_relative_to(ROOT) and path.exists(),(page,target))

    def test_figure_inventory(self):
        figures = ROOT/'docs/figures'
        guide = (figures/'README.md').read_text(encoding='utf8')
        index = re.findall(r'^\| \[(\d+) / .*?\]\(([^)]+\.png)\)',guide,re.M)
        self.assertEqual([int(n) for n,_ in index],list(range(1,24)))
        self.assertEqual(sorted(name for _,name in index),sorted(p.name for p in figures.glob('*.png')))

    def test_abstract_distinguishes_filtered_rows(self):
        try:
            import PIL
        except ImportError:
            self.skipTest('Figure checks require Pillow')
        from plot_abstract import summarize
        def row(i,h4,h24):
            return dict(a=dict(discovery=str(i).upper(),status='filtered' if i is None else 'tested'),
                        b=dict(discovery=str(h4).upper()),c=dict(discovery=str(h24).upper()))
        self.assertEqual(summarize([row(True,False,True),row(None,False,True),
                                    row(True,False,False),row(False,True,True)]),(2,2,1,1,1))

    def test_approved_evidence(self):
        # Compare archived evidence and the statistical plan against the fixed Phase 13 audit commit.
        paths = ['metadata','docs/statistical-analysis-plan.md']
        baseline = '1f046b5c8aa220e516c31cec8a1ade0420232097'
        subprocess.run(['git','diff','--exit-code','--quiet',baseline,'--',*paths],
                       cwd=ROOT,check=True)


if __name__=='__main__':
    unittest.main()
