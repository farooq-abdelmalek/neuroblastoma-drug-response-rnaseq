"""Render the study design, Salmon inputs and completed RNA-seq analyses."""
from collections import Counter
import csv
import json

from figure_style import Plate, GRAY, INK, PAPER, ROOT
import review_quant


def rows(name):
    with (ROOT/'metadata'/name).open(encoding='utf8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def design():
    samples = rows('GSE104526_design.tsv')
    headers = rows('qc/lane_counts.tsv')
    lanes = {r['run']: r for r in headers}
    if len(samples) != len(headers) or len({r['run'] for r in samples} & lanes.keys()) != 16:
        raise ValueError('Check sample and lane assignments')
    groups = Counter()
    for r in samples:
        h = lanes[r['run']]
        if r['spots'] != h['reads'] or int(r['bases']) != 50*int(r['spots']):
            raise ValueError('Read totals or lengths changed')
        groups[r['drug'], r['hours'], h['lane']] += 1
    expected = {(d, t, l): 2 for d in ('DMSO', 'HCI2509') for t in ('4', '24') for l in ('1', '2')}
    if groups != expected or len(samples) != 16:
        raise ValueError('Review the design before plotting')
    return groups, sum(int(r['spots']) for r in samples)


def main():
    groups, reads = design()
    primary = review_quant.check(review_quant.load())
    if sum(row['reads'] for row in primary) != reads:
        raise ValueError('Primary results and study design differ')
    report = json.loads((ROOT/'metadata/reference/primary_report.json').read_text())
    index = json.loads((ROOT/'metadata/reference/salmon_index.json').read_text())
    if index['status']!='index_verified' or index['targets']['reported']!=report['metrics']['primary_transcripts']:
        raise ValueError('Check the Salmon reference before rendering')
    p = Plate(1, 'Study workflow', 'From reads to drug response',
              'Does the effect of HCI-2509 on gene expression in NGP neuroblastoma cells change between 4 and 24 hours?', 1512)
    t = p.text
    p.line(748, 384, 748, 1395)
    t(96, 454, 'A /   EXPERIMENTAL DESIGN', 29, 'bold')
    t(90, 588, sum(groups.values()), 142, 'title')
    t(320, 570, 'RNA-seq libraries', 38, 'bold', maxw=390)
    t(320, 627, '50 bp, single-end', 34, 'mono', GRAY)
    p.line(96, 720, 692, 720)
    t(96, 780, 'Exposure', 32, 'bold')
    for x, hour in [(410,'4'), (610,'24')]:
        t(x, 780, hour+' h', 32, 'mono', align='m')
        for y, drug in [(888,'DMSO'), (999,'HCI2509')]:
            k = 0
            for lane in ['1','2']:
                for _ in range(groups[drug, hour, lane]):
                    cx = x - 57 + 38*k
                    p.draw.ellipse((cx-13, y-13, cx+13, y+13), fill=INK if lane=='1' else PAPER,
                                   outline=INK, width=3)
                    k += 1
    for y in (833,944,1055):
        p.line(96,y,692,y)
    t(96, 888, 'DMSO', 35)
    t(96, 999, 'HCI-2509', 35)
    for x, label, fill in [(110, 'Lane 1', INK), (369, 'Lane 2', PAPER)]:
        p.draw.ellipse((x-13,1116,x+13,1142),fill=fill,outline=INK,width=3)
        t(x+33, 1129, label, 33)
    t(96, 1236, 'One circle represents one library.', 33, color=GRAY, maxw=598)
    t(96, 1288, 'Each group spans both lanes.', 33, color=GRAY, maxw=598)

    # Raw libraries and a reference index are separate inputs to quantification.
    t(808, 454, 'B /   READS', 29, 'bold')
    t(1474, 454, 'C /   REFERENCE', 29, 'bold')
    for x, state, title, first, second in [
            (808, 'COMPLETE', 'Raw read QC', f'{reads:,} reads', 'FastQC + MultiQC'),
            (1474, 'VERIFIED', 'Salmon index', f"GENCODE v{report['release']}  /  GRCh38",
             f"{index['targets']['reported']:,} targets + {index['targets']['indexed_decoys']:,} decoys")]:
        t(x, 532, state, 29, 'mono', GRAY)
        t(x, 607, title, 46, 'title', maxw=584)
        t(x, 683, first, 33, 'mono', maxw=584)
        t(x, 737, second, 33, maxw=584)
    for x in (1100, 1770):
        p.line(x,795,x,837,INK,3)
    p.line(1100,837,1770,837,INK,3)
    p.line(1435,837,1435,886,INK,3)
    p.draw.polygon([(1423,877),(1447,877),(1435,896)],fill=INK)
    p.line(808,923,2064,923)
    t(808, 981, 'D /   DOWNSTREAM ANALYSIS', 29, 'bold')
    t(2064, 981, '01-05 COMPLETE', 29, 'mono', GRAY, 'r')
    paths = json.loads((ROOT/'metadata/pathways/summary.json').read_bytes())
    for i, (tool, action) in enumerate([
            ('Salmon', f'Quantified all {len(primary)} libraries'),
            ('tximport', 'Imported genes for DESeq2 sample QC'),
            ('DESeq2', 'Tested the drug × time interaction'),
            ('Sensitivity', 'Checked library omissions and fragment lengths'),
            ('fgsea', f"Tested {paths['tested']:,} Reactome pathways")]):
        y=1055+73*i
        t(808, y, f'{i+1:02}', 30, 'mono', GRAY)
        t(904, y, tool, 34, 'bold')
        t(1200, y, action, 34, maxw=860)
        if i<4:
            p.line(808, y+36, 2064, y+36)
    p.save('workflow.png', 'Primary test   /   Compare the HCI-2509 versus DMSO log2 fold change at 24 h with the same contrast at 4 h, adjusting for lane.')


if __name__ == '__main__':
    main()
