"""Reproduce figures 13-17 from the verified Phase 9 evidence using Pillow."""
import math
from math import log2, log10, log1p
from PIL import ImageColor
from statistics import mean, stdev
from figure_style import Plate, GRAY, INK, PAPER, LINE, BLUE, RUST, IVORY, NEUTRAL, GRID, marker
from review_de import audit, hit, groups, order, design

def dot(p,x,y,r,color=INK,open_dot=False):
    p.draw.ellipse((x-r,y-r,x+r,y+r),fill=PAPER if open_dot else color,outline=color,
                   width=3 if open_dot else 1)


def axis(p,x0,x1,y0,y1,xt,yt):
    for x,label in xt:
        p.line(x,y0,x,y1,LINE if label=='0' else GRID,2)
        p.text(x,y1+34,label,28,'mono',GRAY,'m')
    for y,label in yt:
        p.line(x0,y,x1,y,LINE if label=='0' else GRID,2)
        p.text(x0-21,y,label,28,'mono',GRAY,'r')


def examples(data):
    p=Plate(13,'Differential expression','How the drug response changes over time',
            'Each estimate compares HCI-2509 with DMSO. The interaction measures how much that comparison changes from 4 h to 24 h.',1570,title_size=82)
    t=p.text
    hits=[r for r in data if hit(r)]
    for x,k,text in [(96,len(hits),'interaction discoveries'),(830,sum(float(r['a']['log2FC'])>0 for r in hits),'positive'),
                     (1482,sum(float(r['a']['log2FC'])<0 for r in hits),'negative')]:
        t(x,487,f'{k:,}',81,'title')
        t(x,576,text,33)
    p.line(96,647,2064,647)
    for x,head in [(96,'A /   GENE'),(374,'B /   DRUG EFFECT   ·   LOG2'),(1390,'C /   INTERACTION   ·   95% CI')]:
        t(x,705,head,29,'bold')
    marker(p,978,705,INK,hollow=True,size=12)
    t(1004,705,'4 h',31)
    marker(p,1126,705,BLUE,square=True,size=11)
    t(1152,705,'24 h',31)
    X=lambda v:840+215*v
    for v in range(-2,3):
        p.line(X(v),783,X(v),1340,INK if v==0 else GRID,2)
        t(X(v),1380,f'{v:+d}' if v else '0',30,'mono',GRAY,'m')
    for j,key in enumerate(['PGK1','H1-0','INSIG1','MYCN','TP53','CDKN1A']):
        r,=[r for r in hits if r['symbol']==key]
        y=831+j*92
        t(96,y,key,39,'bold')
        for k,off in [('b',-16),('c',16)]:
            v,lo,hi=[float(r[k][field]) for field in ('log2FC','lo95','hi95')]
            assert -2.2<lo<hi<2.2
            color = INK if k=='b' else BLUE
            p.line(X(lo),y+off,X(hi),y+off,color,5)
            marker(p,X(v),y+off,color,square=k=='c',hollow=k=='b')
        v,lo,hi=[float(r['a'][field]) for field in ('log2FC','lo95','hi95')]
        t(1390,y,f'{v:+.2f}',40,'mono')
        t(2064,y,f'[{lo:+.2f}, {hi:+.2f}]',34,'mono',GRAY,'r')
        if j<5:
            p.line(96,y+46,2064,y+46,GRID)
    p.save('interaction-effects.png','Selected examples   /   Bars show pointwise 95% Wald intervals. The interaction is the 24 h estimate minus the 4 h estimate on the log2 scale.')


def ma(data):
    p = Plate(14,'Mean abundance','Drug effects across expression levels',
              'Each dot is a gene with an adjusted p-value. Color shows the direction of effects that meet the 5% FDR threshold.',
              1670,title_size=82)
    t = p.text
    for x,c,s in [(108,BLUE,'Negative'),(435,RUST,'Positive'),(750,NEUTRAL,'Adjusted p > 0.05')]:
        marker(p,x,453,c,size=13)
        t(x+30,453,s,33)
    t(2064,453,'Unshrunken estimates',32,'mono',GRAY,'r')
    p.line(96,515,2064,515)
    for j,k in enumerate('abc'):
        left = 175+j*676
        top,bot = 742,1325
        values = [r for r in data if r[k]['status']=='tested']
        scores = [(float(r[k]['log2FC']),float(r[k]['padj']),math.log10(float(r['x']['baseMean']))) for r in values]
        t(left-54,584,['A /   INTERACTION','B /   4 HOURS','C /   24 HOURS'][j],35,'bold')
        t(left-54,654,f'{sum(hit(r,k) for r in values):,} of {len(values):,} significant',32,'mono',GRAY)
        X = lambda v:left+(v+1.5)*534/7.1
        Y = lambda b:(top+bot)/2-min(4,max(-4,b))*(bot-top)/8
        axis(p,left,left+534,top,bot,[(X(x),str(x)) for x in [-1,0,1,2,3,4,5]],
             [(Y(y),str(y)) for y in [-4,-2,0,2,4]])
        for b,q,m in sorted(scores,key=lambda item:item[1],reverse=True):
            dot(p,X(m),Y(b),2,NEUTRAL if q>.05 else (BLUE if b<0 else RUST))
        t(left+267,1424,f'{sum(abs(b)>4 for b,q,m in scores)} beyond ±4',29,'mono',GRAY,'m')
    t(96,1501,'X   /   Log10 mean normalized count',33,'bold')
    t(2064,1501,'Y   /   Log2 fold change',33,'bold',align='r')
    p.save('de-ma.png','Values outside the axes appear at the edges. The interaction and pooled time-specific tests use separate BH corrections.')


def strongest(records,k,positive):
    return min((r for r in records if hit(r,k) and (float(r[k]['stat'])>0)==positive),
               key=lambda r:(-abs(float(r[k]['stat'])),r['gene_id']))


def volcano(data):
    p = Plate(15,'Differential expression','Effect size and statistical evidence',
              'The interaction compares the drug response at 24 h with the response at 4 h. Each time point compares HCI-2509 with DMSO.',
              1880,title_size=82)
    t = p.text
    for x,c,s in [(108,BLUE,'Negative'),(387,RUST,'Positive'),(655,NEUTRAL,'Adjusted p > 0.05')]:
        marker(p,x,453,c,size=13)
        t(x+30,453,s,33)
    p.line(1301,453,1321,453,INK,3)
    p.line(1333,453,1353,453,INK,3)
    t(1375,453,'Adjusted p = 0.05',32)
    t(2064,453,'FDR   /   5%',32,'mono',GRAY,'r')
    p.line(96,515,2064,515)
    for j,k in enumerate('abc'):
        left = 175+j*676
        right = left+534
        top,bot = 742,1325
        values = [r for r in data if r[k]['status']=='tested']
        scores = [(float(r[k]['log2FC']),float(r[k]['padj'])) for r in values]
        t(left-54,584,['A /   INTERACTION','B /   4 HOURS','C /   24 HOURS'][j],35,'bold')
        t(left-54,654,f'{sum(hit(r,k) for r in values):,} of {len(values):,} significant',32,'mono',GRAY)
        X = lambda b: (left+right)/2+min(4,max(-4,b))*534/8
        Y = lambda s: bot-(bot-top)*log1p(s)/log1p(200)
        for x in [-4,-2,0,2,4]:
            p.line(X(x),top,X(x),bot,LINE if x==0 else GRID,2)
            t(X(x),bot+41,str(x),30,'mono',GRAY,'m')
        for s in [0,1,5,20,50,200]:
            p.line(left,Y(s),right,Y(s),LINE if s==0 else GRID,2)
            t(left-16,Y(s),s,29,'mono',GRAY,'r')
        for b,q in sorted(scores,key=lambda item:item[1],reverse=True):
            x,y = X(b),Y(-log10(max(q,1e-200)))
            color = NEUTRAL if q>.05 else (BLUE if b<0 else RUST)
            p.draw.ellipse((x-2.4,y-2.4,x+2.4,y+2.4),fill=color)
        y = Y(-log10(.05))
        for xx in range(left,right,20):
            p.line(xx,y,xx+11,y,INK,3)
        p.line(left-54,1423,right,1423)
        for pos,color in [(False,BLUE),(True,RUST)]:
            r = strongest(values,k,pos)
            b,q = float(r[k]['log2FC']),float(r[k]['padj'])
            x,y = X(b),Y(-log10(max(q,1e-200)))
            for radius,edge in [(15,PAPER),(12,INK),(9,PAPER),(6,color)]:
                p.draw.ellipse((x-radius,y-radius,x+radius,y+radius),fill=edge)
            y = 1479+62*pos
            p.line(left-53,y-17,left-53,y+17,color,10)
            t(left-26,y,r['symbol'],35,'bold',INK,maxw=310)
            t(right,y,f'{b:+.2f}',36,'mono',INK,'r')
        t(left-54,1615,f'{sum(abs(b)>4 for b,q in scores)} beyond ±4  /  {sum(q<1e-200 for b,q in scores)} above 200',28,'mono',GRAY)
    t(96,1702,'X   /   Log2 fold change',33,'bold')
    t(2064,1702,'Y   /   −log10 adjusted p   ·   log(1 + y) spacing',33,'bold',align='r')
    p.save('de-volcano.png','Rings mark the largest absolute Wald statistic in each direction among discoveries. Values outside the axes appear at the edges.')


def diagnostics(data):
    p=Plate(16,'Model diagnostics','Dispersion and sample influence',
            'Dispersion describes variability beyond simple counting noise. Cook’s distance flags observations that can strongly affect a fitted model.',1550,title_size=82)
    t=p.text
    t(96,455,'A /   DISPERSION BY MEAN COUNT',30,'bold')
    t(96,531,'Log10 dispersion',32,color=GRAY)
    X=lambda v:225+135*(v+1.5)
    Y=lambda v:1182-108*(v+3.5)
    axis(p,225,X(5.6),Y(2.2),1182,[(X(x),str(x)) for x in range(-1,6)],[(Y(y),str(y)) for y in range(-3,3)])
    pairs=sorted((math.log10(float(r['x']['baseMean'])),math.log10(float(r['x']['disp_final'])),
                  math.log10(float(r['x']['disp_fit']))) for r in data)
    for x,y,_ in pairs:
        dot(p,X(x),Y(y),2,'#868581')
    points=[(X(x),Y(f)) for x,_,f in pairs]
    for color,width in [(PAPER,10),(INK,5)]:
        p.draw.line(points,fill=color,width=width)
    t(700,1289,'Log10 mean normalized count',31,color=GRAY,align='m')
    flags=[r for r in data if r['x']['cook_flag']=='TRUE']
    for r in flags:
        x=X(math.log10(float(r['x']['baseMean'])))
        y=Y(math.log10(float(r['x']['disp_final'])))
        p.draw.ellipse((x-11,y-11,x+11,y+11),outline=PAPER,width=4)
        p.draw.ellipse((x-9,y-9,x+9,y+9),outline=RUST,width=4)
    dot(p,147,1360,7,'#868581')
    t(170,1360,'Gene estimate',31)
    p.line(438,1360,486,1360,INK,5)
    t(508,1360,'Fitted trend',31)
    dot(p,780,1360,11,RUST,True)
    t(806,1360,'Influence flag',31)
    p.line(1270,385,1270,1433)
    t(1330,455,'B /   INFLUENCE CHECK',30,'bold')
    r,=[r for r in flags if hit(r)]
    t(1330,568,f'{len(flags)}',83,'title')
    t(1473,570,'genes above the Cook’s cutoff',34,maxw=590)
    t(1330,668,'One met the interaction threshold.',34,'bold')
    t(1330,747,'KLF5   /   DMSO at 24 h',39,'title')
    t(1330,818,'Normalized counts',30,color=GRAY)
    meta=design()
    for j,run in enumerate(groups()['DMSO_24']):
        index=next(i for i,s in enumerate(meta) if s['run']==run)
        v=r['v'][index]
        y=902+84*j
        t(1330,y,run,29,'mono')
        p.line(1555,y,1905,y)
        influential = run==r['x']['cook_run']
        p.line(1555,y,1555+v*350/650,y,RUST if influential else INK,13)
        if influential:
            t(1514,y,'*',35,'bold')
        t(2064,y,f'{v:.1f}',32,'mono',align='r')
    p.line(1330,1224,2064,1224)
    t(1330,1290,'Retain all 16 libraries.',34,'bold')
    t(1330,1355,'* Highest Cook’s distance for KLF5.',32,maxw=734)
    p.save('de-diagnostics.png','All 17,845 genes   /   The diagnostic compares each gene’s maximum Cook’s distance with 5.316. Flags do not change the discovery list.')


def shade(z):
    weight = min(abs(z)/2,1)
    lo,hi = map(ImageColor.getrgb,(IVORY,BLUE if z<0 else RUST))
    return tuple(round(a+(b-a)*weight) for a,b in zip(lo,hi))


def heatmap(data):
    p = Plate(17,'Selected profiles','Gene expression across the 16 libraries',
              'Compare each gene with its own average across libraries. Blue is below the average, ivory is near it and terracotta is above it.',
              1980,title_size=82)
    t = p.text
    samples = design()
    ids = [r['run'] for r in samples]
    selected = [r for r in data if hit(r)]
    first = sorted(selected,key=lambda r:(-abs(float(r['a']['stat'])),r['gene_id']))[:12]
    second = sorted(selected,key=order)[:8]
    blocks = groups()
    assert len(set(r['gene_id'] for r in first+second))==20
    assert sorted(sum(blocks.values(),[]))==sorted(ids)
    t(96,455,'A /   12 LARGEST ABSOLUTE WALD STATISTICS',31,'bold')
    t(2064,455,'INTERACTION',30,'bold',align='r')
    t(96,541,'Gene',32,color=GRAY)
    t(2064,541,'Log2',31,'mono',GRAY,'r')
    start = lambda j: 394+375*j
    for j,key in enumerate(blocks):
        label = key.replace('HCI2509','HCI-2509').replace('_','   ')+' h'
        t(start(j)+166,541,label,32,'bold',align='m')
        for k,run in enumerate(blocks[key]):
            x = start(j)+84*k+40
            t(x,597,run[-3:],28,'mono',GRAY,'m')
            marker(p,x,641,INK,hollow=samples[ids.index(run)]['lane']=='2',size=9)
    for row,r in enumerate(first+second):
        y = 700+48*row+(100 if row>=12 else 0)
        t(96,y,r['symbol'],33,'bold',maxw=275)
        t(2064,y,f"{float(r['a']['log2FC']):+.2f}",33,'mono',align='r')
        log = [log2(x+1) for x in r['v']]
        mu,s = mean(log),stdev(log)
        for j,key in enumerate(blocks):
            for k,run in enumerate(blocks[key]):
                x = start(j)+k*84
                z = (log[ids.index(run)]-mu)/s
                p.draw.rectangle((x,y-22,x+80,y+22),fill=shade(z),outline='#D5D1C9',width=1)
    t(96,1303,'B /   8 LARGEST ABSOLUTE APEGLM ESTIMATES',31,'bold')
    for i in range(481):
        p.line(219+i,1780,219+i,1811,shade(i/120-2),1)
    t(96,1796,'−2 SD',30,'mono')
    t(723,1796,'+2 SD',30,'mono')
    p.line(459,1776,459,1815,INK,2)
    t(459,1840,'0',28,'mono',GRAY,'m')
    for j in range(2):
        marker(p,954+j*236,1796,INK,hollow=j==1,size=11)
        t(982+j*236,1796,f'Lane {j+1}',32)
    t(2064,1796,'Run prefix   /   SRR6127',30,'mono',GRAY,'r')
    p.save('de-heatmap.png','Row z-scores of log2(normalized count + 1), capped at ±2 SD. The right column shows the original interaction estimates for selected genes.')


if __name__=='__main__':
    data=audit()
    examples(data)
    ma(data)
    volcano(data)
    diagnostics(data)
    heatmap(data)
