"""Graphical abstract from the reviewed estimates, without refitting any models."""
from figure_style import Plate, BLUE, GRAY, GRID, INK, marker
from review_de import audit, hit, design
from collections import Counter


def summarize(rows):
    late = [r for r in rows if hit(r,'c') and not hit(r,'b')]
    return (sum(hit(r) for r in rows), len(late), sum(hit(r) for r in late),
            sum(r['a']['status']=='filtered' for r in late),
            sum(hit(r) and not hit(r,'b') and not hit(r,'c') for r in rows))


def plot(rows):
    calls, late, both, filtered, neither = summarize(rows)
    groups = Counter((s['hours'],s['drug']) for s in design())
    if groups != Counter({(t,d):4 for d in ('DMSO','HCI2509') for t in ('4','24')}):
        raise ValueError('Review the experimental design')
    if (calls,late,both,filtered,neither)!=(6294,5710,4239,26,244):
        raise ValueError('Review the interpretation before updating the figure')
    p = Plate(23,'Graphical abstract','Does the drug response change over time?',
              'NGP neuroblastoma cells   /   3 µM HCI-2509 versus DMSO   /   Four samples per group at each harvest',1350,84)
    t = p.text
    t(96,448,'A  /  CHANGE IN THE DRUG-TO-CONTROL RATIO',32,'bold')
    t(90,582,f'{calls:,}',136,'title')
    t(96,701,'genes showed a change in response',40,'bold')
    t(96,760,'between 4 and 24 hours.',40,'bold')
    t(96,854,f'{len(rows):,} coding genes entered the analysis.',36,'text',GRAY)
    t(96,911,'14,039 passed the expression filter.',36,'text',GRAY)
    p.line(96,970,895,970)
    t(96,1035,'A positive interaction can mean that an',35)
    t(96,1087,'early decrease faded, as for CDKN1A.',35)
    p.line(948,428,948,1178)
    t(1010,448,'B  /  SELECTED RNA-SEQ ESTIMATES',32,'bold')
    for x,label,col,square in [(1024,'4 h',INK,False),(1198,'24 h',BLUE,True)]:
        marker(p,x,532,col,square,not square,13)
        t(x+33,532,label,34,'bold',col)
    t(2064,532,'Pointwise 95% intervals',32,'text',GRAY,'r')
    def axis(value):
        return 1265+(value-.4)*600
    for v in (.5,.75,1,1.25,1.5,1.75):
        x=axis(v)
        p.line(x,600,x,1010,GRAY if v==1 else GRID,3 if v==1 else 2)
        t(x,1050,f'{v:g}',32,'mono',INK,'m')
    for i,name in enumerate(('MYCN','CDKN1A','TP53')):
        r, = [r for r in rows if r['symbol']==name]
        y=665+139*i
        t(1010,y,name,39,'bold')
        for k,pos,color in [('b',y-22,INK),('c',y+22,BLUE)]:
            x,lo,hi=[axis(2**float(r[k][field])) for field in ('log2FC','lo95','hi95')]
            if not 1250<lo<x<hi<2060:
                raise ValueError('Check axis range for '+name)
            p.line(lo,pos,hi,pos,color,6)
            for end in (lo,hi):
                p.line(end,pos-10,end,pos+10,color,4)
            marker(p,x,pos,color,k=='c',k=='b',13)
    t(1640,1124,'HCI-2509 / DMSO    (1 = equal RNA abundance)',32,'text',GRAY,'m')
    p.save('graphical-abstract.png',
           f'Lane-adjusted interaction, 5% FDR. Of {late:,} genes significant only at 24 h, {both:,} also passed the interaction test.')


if __name__=='__main__':
    plot(audit())
