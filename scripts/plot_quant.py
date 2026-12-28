"""Figure 09. Each row is a study library. Axes are specific to each QC metric."""
from figure_style import Plate, GRAY, LINE, PAPER, INK, BLUE, marker
from review_quant import check, load


def main():
    rows = sorted(check(load()), key=lambda r: (r['hours'], r['drug'], r['replicate']))
    rate = 100 * sum(r['mapped'] for r in rows) / sum(r['reads'] for r in rows)
    p = Plate(9, 'Primary quantification', 'Where the reads mapped',
              'Salmon classified all 16 libraries as unstranded. Each row shows one library, grouped by exposure and time.', 1952,title_size=82)
    t = p.text
    t(96, 454, 'A /   READS MAPPED TO TRANSCRIPTS', 29, 'bold')
    t(91, 578, f'{rate:.2f}%', 116, 'title')
    t(96, 686, f"{sum(r['mapped'] for r in rows):,} of {sum(r['reads'] for r in rows):,} reads", 33, 'mono')
    p.line(748, 429, 748, 715)
    t(810, 454, 'B /   SHARE OF COUNTS IN THE TOP 100 TRANSCRIPTS', 29, 'bold')
    tx = [r['top100_pct'] for r in rows if r['hours']==24 and r['drug']=='HCI2509']
    other = [r['top100_pct'] for r in rows if r['hours']!=24 or r['drug']!='HCI2509']
    for x, values, label in [(810, tx, 'HCI-2509 at 24 h'), (1470, other, 'All other libraries')]:
        t(x, 579, f'{min(values):.2f}–{max(values):.2f}%', 76, 'title', maxw=590)
        t(x, 686, f'{label}   /   n = {len(values)}', 33, maxw=585)
    p.line(96, 767, 2064, 767, INK)
    t(96, 827, 'C /   LIBRARY PROFILES', 29, 'bold')
    t(610, 827, 'All values in %. Each column uses its own scale.', 31, 'text', GRAY, maxw=920)
    for x, lane in [(1648, 1), (1872, 2)]:
        p.draw.ellipse((x-10,817,x+10,837), fill=INK if lane==1 else PAPER, outline=INK,width=3)
        t(x+28, 827, f'Lane {lane}', 31)
    cols = [('Mapped','mapped_pct',91,94), ('Decoy','decoy_pct',0.15,0.35),
            ('Forward','forward_mapping_pct',49.9,50.5), ('Duplication','duplication_pct',40,53),
            ('Top 100','top100_pct',15,21)]
    t(96, 922, 'Group', 32, 'bold')
    t(346, 922, 'Run', 32, 'bold')
    for j,(label,key,lo,hi) in enumerate(cols):
        x = 592 + j*306
        t(x, 922, label, 32, 'bold')
        for side, tick in enumerate((lo,hi)):
            t(x + side*144, 982, f'{tick:g}', 27, 'mono', GRAY, 'm')
            p.line(x + side*144, 1018, x + side*144, 1797, LINE, 1)
    for i,r in enumerate(rows):
        color = BLUE if r['drug']=='HCI2509' else INK
        y = 1050 + (i//4)*196 + (i%4)*45
        if i%4 == 0:
            p.line(96,y-32,2064,y-32)
            t(96,y+40,'HCI-2509' if r['drug']=='HCI2509' else 'DMSO', 33, 'bold',color)
            t(96,y+95,f"{r['hours']} h",32,'mono',GRAY)
        t(346,y,r['run'],31,'mono')
        for j,(_,key,lo,hi) in enumerate(cols):
            x = 592 + j*306
            v = r[key]
            if not lo <= v <= hi:
                raise ValueError(f'Expand {key} axis')
            center = x + round(144*(v-lo)/(hi-lo))
            p.line(x,y,x+144,y)
            marker(p,center,y,color,hollow=r['lane']==2)
            t(x+262,y,f'{v:.2f}',31,'mono',align='r')
    p.save('quantification-qc.png', 'Mapped and decoy shares use all reads. Forward uses orientation counts. FastQC estimates duplication. Top 100 uses estimated fragment counts.')


if __name__ == '__main__':
    main()
