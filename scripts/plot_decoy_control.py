#!/usr/bin/env python3
"""Rebuild the synthetic control diagram from the pilot fixture and archived report."""
import json

import index_pilot as pilot
from figure_style import Plate, GRAY, INK, PAPER


def main():
    report = json.loads((pilot.META/'pilot_result.json').read_text())['synthetic']
    counts = report['counts']
    total = report['processed']
    values = [int(counts['unique1']), int(counts['copy1']+counts['copy2']), report['decoy_fragments']]
    if sum(values) != total or sum(values[:2]) != report['mapped'] or counts['similar1'] != 0:
        raise ValueError('Pilot accounting changed. Review the figure.')
    tx, genome = pilot.fixture()
    read = genome[4000:4050]
    transcript = tx['similar1'][4000:4050]
    if [i for i in range(50) if read[i] != transcript[i]] != [24]:
        raise ValueError('The example no longer matches the test design')

    p = Plate(3, 'Synthetic control', 'Why include a genomic decoy?',
              'A read can resemble a transcript even when it comes from a different part of the genome.', 1430)
    t = p.text
    t(96, 454, 'A /   SEQUENCE COMPARISON', 29, 'bold')
    t(1110, 454, 'BASES 19–31', 29, 'mono', GRAY, 'm')
    t(2064, 454, 'FULL READ MATCH', 29, 'mono', GRAY, 'r')
    p.line(96, 505, 2064, 505)
    rows = [('Genomic read', read, ''), ('Similar transcript', transcript, '49 / 50'),
            ('Genomic decoy', read, '50 / 50')]
    for j, (name, seq, score) in enumerate(rows):
        y = 566+90*j
        t(96, y, name, 39, 'bold' if j == 0 else 'text')
        for i, base in enumerate(seq[18:31]):
            x = 1110+70*(i-6)
            if i == 6:
                p.draw.rectangle((x-29,y-34,x+29,y+34),fill=INK if j == 1 else PAPER,
                                 outline=INK,width=2)
            t(x, y, base, 48, 'mono', PAPER if i == 6 and j == 1 else INK, 'm')
        t(2064, y, score, 44, 'mono', align='r')
    p.line(96, 806, 2064, 806)
    t(96, 866, 'The transcript differs at base 25. The decoy matches all 50 bases, so Salmon excludes the read from transcript estimates.',
      35, color=GRAY, maxw=1968)
    p.line(96, 938, 2064, 938, INK)
    p.line(748, 938, 748, 1313)
    t(96, 1005, 'B /   PILOT RESULTS', 29, 'bold')
    t(90, 1130, f'{total:,}', 116, 'title')
    t(96, 1241, 'Simulated reads', 37)
    names = ['Unique transcript', 'Identical pair combined', 'Classified as decoy']
    x = 808
    for i, (n, name, shade) in enumerate(zip(values, names, [INK, '#717171', '#BBBBBB'])):
        end = x+round(1256*n/total)
        p.draw.rectangle((x,1000,end-1,1049),fill=shade)
        x = end
        y = 1113+73*i
        p.draw.rectangle((808,y-13,834,y+13),fill=shade)
        t(864, y, name, 34)
        t(1760, y, f'{n:,}', 36, 'mono', align='r')
        t(2064, y, f'{n/total:.1%}', 36, 'mono', align='r')
    p.save('decoy-control.png', 'Salmon 1.12.0   /   The similar transcript received zero estimated reads. The pilot used simulated sequences only.')


if __name__ == '__main__':
    main()
