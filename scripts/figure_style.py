"""Shared publication layout for quantitative and explanatory figures."""
from functools import lru_cache
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
PAPER, INK, GRAY, LINE, SAGE = '#F4F2ED', '#1A1A1A', '#555555', '#B4B4B4', '#2D6A4F'
BLUE, RUST, IVORY, NEUTRAL = '#326681', '#B85C43', '#FAF8F3', '#B8B8B2'
GRID = '#DAD8D3'


def marker(p, x, y, color, square=False, hollow=False, size=10):
    draw = p.draw.rectangle if square else p.draw.ellipse
    x, y = round(x), round(y)
    draw((x-size, y-size, x+size, y+size), fill=PAPER if hollow else color,
         outline=color, width=5)


FACES = {
    'title': ('georgiab.ttf', 'LiberationSerif-Bold.ttf', 'DejaVuSerif-Bold.ttf'),
    'text': ('arial.ttf', 'LiberationSans-Regular.ttf', 'DejaVuSans.ttf'),
    'bold': ('arialbd.ttf', 'LiberationSans-Bold.ttf', 'DejaVuSans-Bold.ttf'),
    'mono': ('consola.ttf', 'LiberationMono-Regular.ttf', 'DejaVuSansMono.ttf'),
}


@lru_cache(None)
def face(style, size):
    for name in FACES[style]:
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    raise RuntimeError(f'Install one of {FACES[style]}')


class Plate:
    def __init__(self, number, section, title, description, height=1480, title_size=96):
        self.image = Image.new('RGB', (2160, height), PAPER)
        self.draw = ImageDraw.Draw(self.image)
        self.text(96, 74, 'NGP    /    BULK RNA-SEQ', 28, 'bold')
        self.text(808, 74, section.upper(), 28, 'bold')
        self.text(2064, 74, f'GSE104526     /     FIG. {number:02}', 29, 'mono', align='r')
        self.line(96, 118, 2064, 118, INK, 3)
        self.text(90, 215, title, title_size, 'title', maxw=1974)
        self.text(96, 313, description, 38, 'text', GRAY, maxw=1968)
        self.line(96, 384, 2064, 384, INK)

    def text(self, x, y, value, size=34, style='text', color=INK, align='l', maxw=None):
        value = str(value)
        font = face(style, size)
        if maxw:
            while self.draw.textlength(value, font=font) > maxw and size > 26:
                size -= 1
                font = face(style, size)
            if self.draw.textlength(value, font=font) > maxw:
                raise ValueError(f'Text wider than column: {value}')
        self.draw.text((x, y), value, fill=color, font=font, anchor=align+'m')

    def line(self, x, y, end_x, end_y, color=LINE, width=2):
        self.draw.line((x, y, end_x, end_y), fill=color, width=width)

    def save(self, filename, note):
        y = self.image.height - 117
        self.line(96, y, 2064, y, INK)
        self.text(96, y+56, note, 32, 'text', GRAY, maxw=1968)
        out = ROOT/'docs/figures'/filename
        out.parent.mkdir(parents=True, exist_ok=True)
        self.image.save(out, optimize=True)
