"""Figure 06. Only distinguishable source templates, paired clean and altered reads."""
from figure_style import Plate, GRAY, INK, SAGE, LINE
from scale_results import audit, pool, load


def main():
    rows=audit(load('chr22_scale'))
    n,errors=pool(rows)
    m,retained=pool(rows,['transcript'])
    p=Plate(6,'Chromosome 22 simulation','Which genomic reads slip through?',
            'A decoy gives genomic reads an alternative match. The same 50-base reads were tested against four references.',1540)
    t=p.text
    t(96,457,'A /   FALSE TRANSCRIPT MATCHES',30,'bold')
    t(2064,457,'B /   TRANSCRIPT READS LOST',30,'bold',align='r')
    t(96,523,f'Genomic reads assigned to any transcript, out of {n:,}',35,color=GRAY)
    t(2064,523,f'Out of {m:,} controls',35,color=GRAY,align='r')
    start,end=625,1380
    p.line(1700,568,1700,1032)
    for k in (0,10,20,30):
        x=start+round((end-start)*k/30)
        t(x,607,f'{k}%',29,'mono',GRAY,'m')
        p.line(x,645,x,1032,LINE)
    labels=['No decoys','Pilot union','Strict minimap2','Extended minimap2']
    for j,i in enumerate((0,2,3,1)):
        y=691+98*j
        color=SAGE if errors[i]==min(errors) else INK
        t(96,y,labels[i],38,'bold',maxw=490)
        x=start+round((end-start)*errors[i]/n/0.30)
        p.line(start,y,x,y,color,27)
        t(1626,y,f'{errors[i]/n:.2%}',43,'mono',color,'r')
        t(2064,y,m-retained[i],43,'mono',SAGE if retained[i]==max(retained) else INK,'r')
    p.line(96,1073,2064,1073,INK)
    t(96,1149,'C /   WHERE THE GAP REMAINS',30,'bold')
    gap=errors[3]-errors[1]
    _,subset=pool(rows,['mash_only'])
    t(90,1281,f'{subset[3]-subset[1]:,} of {gap:,}',88,'title',maxw=665)
    t(815,1248,'net additional false matches with extended minimap2 came from regions',38,maxw=1249)
    t(815,1310,'that only MashMap found in the initial screen.',38,maxw=1249)
    p.save('decoy-screen.png','Lower is better in both panels. Each distinguishable template contributed two reads. This panel cannot estimate study-wide error rates.')


if __name__=='__main__':
    main()
