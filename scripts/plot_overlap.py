"""Figure 08. Absolute counts for genomic probes in the final reference test."""
from figure_style import Plate, GRAY, INK
from overlap_results import verified


def main():
    shared, other = verified()
    rows = (shared, other)
    total = sum(sum(r.values()) for r in rows)
    mapped = sum(r['t'] for r in rows)
    p = Plate(8, 'Reference validation', 'When a genomic probe matches a transcript',
              f'We checked both orientations of {total:,} simulated 50-base probes from genomic decoy candidates against the transcript reference.',
              height=1330)
    t = p.text
    t(96, 453, 'A /   TRANSCRIPT MAPPINGS', 31, 'bold')
    t(96, 575, f"{shared['t']:,} of {mapped:,}", 94, 'title', maxw=675)
    p.line(798, 435, 798, 650)
    t(866, 474, 'Each of these genomic probes also occurs verbatim', 42, maxw=1198)
    t(866, 538, 'in at least one transcript, in either orientation.', 42, maxw=1198)
    t(866, 617, 'Those 50 bases alone cannot distinguish the two sources.', 36, 'text', GRAY, maxw=1198)
    p.line(96, 706, 2064, 706, INK)
    t(96, 773, 'B /   SALMON OUTCOMES', 31, 'bold')
    t(2064, 773, 'PROBE COUNTS   /   COMMON SCALE', 29, 'mono', GRAY, 'r')
    columns = [('t', 'Transcript', INK, 1420), ('d', 'Decoy', '#797979', 1642),
               ('u', 'Unmapped', '#C7C7C7', 1878)]
    t(96, 881, 'Exact 50-base match in a transcript', 34, 'bold')
    for key, name, color, x in columns:
        t(x, 881, name, 32, 'bold', align='r')
        p.line(x-145, 923, x, 923, color, 12)
    t(2064, 881, 'Total', 32, 'bold', align='r')
    unit = 920 / max(sum(row.values()) for row in rows)
    for y, label, row in zip((1000, 1128), ('Yes', 'No'), rows):
        t(96, y, label, 42, 'bold')
        x0 = 240
        for key, _, color, x in columns:
            x1 = x0 + unit * row[key]
            if row[key]:
                p.draw.rectangle((round(x0), y-25, round(x1)-1, y+25), fill=color)
            t(x, y, f'{row[key]:,}', 44, 'mono', align='r')
            x0 = x1
        t(2064, y, f'{sum(row.values()):,}', 44, 'mono', align='r')
    p.line(96, 1064, 2064, 1064)
    p.save('probe-overlap.png', 'One central probe per ten candidate intervals. These selected controls cannot estimate the error rate in the 16 study libraries.')


if __name__ == '__main__':
    main()
