"""Visual regression checks for the analytical figures and annotated genes."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
try:
    from PIL import Image, ImageColor
except ImportError:
    Image = None


@unittest.skipIf(Image is None,'Figure checks require Pillow')
class FigureIdentity(unittest.TestCase):
    def test_heatmap_center_and_limits(self):
        import plot_de as plot
        for z,color in [(-3,plot.BLUE),(-2,plot.BLUE),(0,plot.IVORY),(2,plot.RUST),(3,plot.RUST)]:
            self.assertEqual(plot.shade(z),ImageColor.getrgb(color))

    def test_volcano_labels(self):
        import plot_de as plot
        rows = plot.audit()
        for k,expected in zip('abc',[['H1-0','PGK1'],['INSIG1','TFRC'],['MAT2A','PGK1']]):
            self.assertEqual([plot.strongest(rows,k,s)['symbol'] for s in [False,True]],expected)

    def test_analytical_palette(self):
        from figure_style import ROOT, BLUE, RUST, PAPER, INK
        for name in ['lane-qc','quantification-qc','sample-pca','sample-correlation',
                     'gene-composition','interaction-effects','de-ma','de-volcano',
                     'de-diagnostics','de-heatmap','omission-stability','fragment-sensitivity',
                     'pathway-overview','pathway-curves','pathway-shared']:
            with self.subTest(name=name), Image.open(ROOT/'docs/figures'/(name+'.png')) as im:
                self.assertEqual(im.width,2160)
                self.assertEqual(im.convert('RGB').getpixel((0,0)),ImageColor.getrgb(PAPER))
                colors = {rgb for _,rgb in im.convert('RGB').getcolors(1000000)}
                self.assertIn(ImageColor.getrgb(INK),colors)
                if name not in ('de-diagnostics','pathway-curves'):
                    self.assertIn(ImageColor.getrgb(BLUE),colors)
                if name.startswith(('de-','pathway-')) or name=='fragment-sensitivity':
                    self.assertIn(ImageColor.getrgb(RUST),colors)


if __name__=='__main__':
    unittest.main()
