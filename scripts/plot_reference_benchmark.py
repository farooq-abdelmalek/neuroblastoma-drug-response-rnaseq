"""Paired reference-only pilot. Timings cover mapper calls, not the full pipeline."""
import json

from figure_style import Plate, GRAY, INK, SAGE, ROOT


def measurements():
    def report(name):
        return json.loads((ROOT/'metadata/reference'/name).read_text())
    first = report('chr22_batch01.json')
    audit = report('chr22_overlap.json')
    second = report('chr22_minimap2.json')
    a = first['steps']['chr22_001']
    b = second['steps']['chr22_batch01']
    stats = second['comparison']
    n = first['verified_queries']
    shared = stats['seeded_bases_in_previous_spans']
    if not (first['checkpoints']['chr22_001']['sha256'] == second['checkpoint'] == audit['checkpoint']
            and first['synthetic'] == second['synthetic']
            and n == a['sketch']['total'] == b['input_queries'] == stats['queries'] == audit['transcripts']
            and 0 < b['seconds'] < a['seconds'] and 0 < shared <= min(stats['seeded_bases'],audit['span_bases'])):
        raise ValueError('Review the paired inputs, time ranking and span definitions before plotting')
    return n, a, b, stats['seeded_bases'], audit['span_bases'], shared


def main():
    n, a, b, new, old, shared = measurements()
    p = Plate(4, 'Reference benchmark', 'A faster search finds different regions',
              f'One run per method on the same {n:,} reference transcripts and masked chromosome 22. No study reads were used.',
              1450)
    t = p.text
    t(96, 453, 'A /   MAPPER PERFORMANCE', 29, 'bold')
    p.line(748,384,748,835)
    t(90, 610, f"{a['seconds']/b['seconds']:.1f}×", 122, 'title', SAGE, maxw=610)
    t(96, 739, 'Time ratio on this batch', 37, maxw=600)
    t(810, 461, 'Mapper', 34, 'bold')
    t(1555, 461, 'Elapsed time', 34, 'bold', align='r')
    t(2064, 461, 'Peak memory', 34, 'bold', align='r')
    for i, (name, data) in enumerate([('MashMap 2',a),('minimap2',b)]):
        y = 602 + 146*i
        p.line(810,y-75,2064,y-75)
        t(810,y,name,40)
        t(1555,y,f"{data['seconds']:,.2f} s",44,'mono',SAGE if i else INK,'r')
        t(2064,y,f"{data['peak_bytes']/2**20:,.1f} MiB",42,'mono',align='r')
    p.line(96,835,2064,835,INK)
    t(96, 908, 'B /   SHARED GENOMIC POSITIONS', 29, 'bold')
    t(2064, 908, f'{shared:,} bp in both sets', 35, 'mono', align='r')
    for i, (name, total) in enumerate([('minimap2 filtered spans',new),('MashMap 2 raw spans',old)]):
        y = 1038 + 117*i
        t(96,y,name,36,maxw=560)
        t(1025,y,f'{total:,} bp',36,'mono',align='r')
        p.draw.rectangle((1100,y-18,1819,y+18),fill='#CCCCCC')
        p.draw.rectangle((1100,y-18,1099+round(720*shared/total),y+18),fill=INK)
        t(2064,y,f'{shared/total:.2%}',38,'mono',align='r')
    t(96,1263,'Black marks the fraction of each set shared with the other. Each bar uses its own total length.',34,color=GRAY,maxw=1968)
    p.save('reference-benchmark.png','The searches use different filters. Timing and overlap alone cannot establish which method gives better expression estimates.')


if __name__ == '__main__':
    main()
