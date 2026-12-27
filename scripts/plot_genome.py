"""Figure 07. Audited sequence spans and recorded mapper container peaks."""
from figure_style import Plate, GRAY, INK, LINE
from genome_results import g, audit, GIB


def main():
    report=g.load('genome_candidates')
    totals=audit(report)
    p=Plate(7,'Reference assembly','Genomic decoys across the assembly',
            'GENCODE v50   /   Candidate sequences from the exon-masked human genome, before Salmon indexing.',1780)
    t=p.text
    for x,label,value in [(96,'CANDIDATE INTERVALS',f"{totals['count']:,}"),
                          (802,'SEQUENCE RETAINED',f"{totals['bases']/1e6:.2f} Mb"),
                          (1545,'PEAK MEMORY',f"{totals['peak_bytes']/GIB:.2f} GiB")]:
        t(x,461,label,28,'bold',GRAY)
        t(x-4,552,value,80,'title',maxw=512)
    p.line(96,634,2064,634,INK)
    t(96,708,'A /   CANDIDATE SEQUENCE BY CHROMOSOME',31,'bold')
    t(2064,708,'MILLION BASES',30,'mono',GRAY,'r')
    t(96,1220,'B /   PEAK MEMORY PER SEARCH GROUP',31,'bold')
    t(2064,1220,'GiB   /   6 GiB LIMIT',30,'mono',GRAY,'r')
    for origin,scale,ticks in [(1080,42,(0,2,4,6)),(1552,41,(0,2,4,6))]:
        for i in ticks:
            y=origin-i*scale
            t(145,y,i,30,'mono',GRAY,'r')
            p.line(172,y,2064,y,LINE if i else INK)
    for i,name in enumerate(g.GROUPS):
        row=report['groups'][name]
        x=211+75*i
        label=name[3:] if name!='other' else 'Other'
        for y in (1127,1595):
            t(x,y,label,32,'mono',align='m')
        y=1080-round(42*row['regions']['extended']['bases']/1e6)
        p.line(x,1079,x,y,INK,40)
        yy=1552-round(41*row['peak_bytes']/GIB)
        p.line(x,1551,x,yy,GRAY,3)
        p.draw.ellipse((x-10,yy-10,x+10,yy+10),fill=INK)
    p.save('genome-candidates.png','“Other” combines chrM and 169 additional contigs. Memory shows the highest minimap2 container peak across ten batches per group.')


if __name__=='__main__':
    main()
