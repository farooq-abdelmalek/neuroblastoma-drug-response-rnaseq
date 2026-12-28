"""Reproduce figures 13-17 from the verified Phase 9 evidence using Pillow."""
import math
from statistics import mean, stdev
from figure_style import Plate, GRAY, INK, PAPER, LINE
from review_de import audit, hit, groups, order, design

LIGHT = '#DAD8D3'
DARK = '#393939'
NAMES = ['Interaction','4 h','24 h']


def dot(p,x,y,r,color=INK,open_dot=False):
    p.draw.ellipse((x-r,y-r,x+r,y+r),fill=PAPER if open_dot else color,outline=color,
                   width=3 if open_dot else 1)


def axis(p,x0,x1,y0,y1,xt,yt):
    for x,label in xt:
        p.line(x,y0,x,y1,LINE if label=='0' else LIGHT,2)
        p.text(x,y1+34,label,28,'mono',GRAY,'m')
    for y,label in yt:
        p.line(x0,y,x1,y,LINE if label=='0' else LIGHT,2)
        p.text(x0-21,y,label,28,'mono',GRAY,'r')


def examples(data):
    p=Plate(13,'Differential expression','How the drug response changes over time',
            'Each estimate compares HCI-2509 with DMSO. The interaction measures how much that comparison changes from 4 h to 24 h.',1570)
    t=p.text
    hits=[r for r in data if hit(r)]
    for x,k,text in [(96,len(hits),'interaction discoveries'),(830,sum(float(r['a']['log2FC'])>0 for r in hits),'positive'),
                     (1482,sum(float(r['a']['log2FC'])<0 for r in hits),'negative')]:
        t(x,487,f'{k:,}',81,'title')
        t(x,576,text,33)
    p.line(96,647,2064,647)
    for x,head in [(96,'A /   GENE'),(374,'B /   DRUG EFFECT   ·   LOG2'),(1390,'C /   INTERACTION   ·   95% CI')]:
        t(x,705,head,29,'bold')
    dot(p,978,705,12,INK,True)
    t(1004,705,'4 h',31)
    dot(p,1126,705,12)
    t(1152,705,'24 h',31)
    X=lambda v:840+215*v
    for v in range(-2,3):
        p.line(X(v),783,X(v),1340,INK if v==0 else LIGHT,2)
        t(X(v),1380,f'{v:+d}' if v else '0',30,'mono',GRAY,'m')
    for j,key in enumerate(['PGK1','H1-0','INSIG1','MYCN','TP53','CDKN1A']):
        r,=[r for r in hits if r['symbol']==key]
        y=831+j*92
        t(96,y,key,39,'bold')
        for k,off in [('b',-16),('c',16)]:
            v,lo,hi=[float(r[k][field]) for field in ('log2FC','lo95','hi95')]
            assert -2.2<lo<hi<2.2
            p.line(X(lo),y+off,X(hi),y+off,INK,4)
            dot(p,X(v),y+off,10,INK,k=='b')
        v,lo,hi=[float(r['a'][field]) for field in ('log2FC','lo95','hi95')]
        t(1390,y,f'{v:+.2f}',40,'mono')
        t(2064,y,f'[{lo:+.2f}, {hi:+.2f}]',34,'mono',GRAY,'r')
        if j<5:
            p.line(96,y+46,2064,y+46,LIGHT)
    p.save('interaction-effects.png','Selected examples   /   Bars show pointwise 95% Wald intervals. The interaction is the 24 h estimate minus the 4 h estimate on the log2 scale.')


def panels(data,volcano):
    if volcano:
        p=Plate(15,'Statistical evidence','Effect size and statistical evidence',
                'Each column shows one comparison. The line marks adjusted p = 0.05. Only genes with an adjusted value are shown.',1580)
    else:
        p=Plate(14,'Mean abundance','Drug effects across expression levels',
                'Each dot represents one gene with an adjusted p-value. Dark points meet the 5% false discovery rate threshold.',1580)
    t=p.text
    for j,k in enumerate('abc'):
        left=175+j*676
        right=left+534
        top,bot=610,1220
        values=[r for r in data if r[k]['status']=='tested']
        scores=[(float(r[k]['log2FC']),float(r[k]['padj']),math.log10(float(r['x']['baseMean']))) for r in values]
        t(left-54,461,'ABC'[j]+' /   '+NAMES[j].upper(),32,'bold')
        t(left-54,534,f'{sum(hit(r,k) for r in values):,} of {len(values):,} genes',32,'mono',GRAY)
        if volcano:
            X=lambda b:(left+right)/2+min(4,max(-4,b))*534/8
            Y=lambda s:bot-610*math.log1p(s)/math.log1p(200)
            axis(p,left,right,top,bot,[(X(x),str(x)) for x in [-4,-2,0,2,4]],
                 [(Y(y),str(y)) for y in [0,1,5,20,50,200]])
        else:
            X=lambda v:left+(v+1.5)*534/7.1
            Y=lambda b:(top+bot)/2-min(4,max(-4,b))*610/8
            axis(p,left,right,top,bot,[(X(x),str(x)) for x in [-1,0,1,2,3,4,5]],
                 [(Y(y),str(y)) for y in [-4,-2,0,2,4]])
        for b,q,m in sorted(scores,key=lambda item:item[1],reverse=True):
            x,y=(X(b),Y(-math.log10(max(q,1e-200)))) if volcano else (X(m),Y(b))
            dot(p,x,y,2,INK if q<=.05 else '#ABAAA6')
        if volcano:
            y=Y(-math.log10(.05))
            for xx in range(left,right,20):
                p.line(xx,y,xx+11,y,INK,3)
        limit=sum(abs(b)>4 for b,q,m in scores)
        note=f'{limit} beyond ±4'
        if volcano:
            note+=f'   /   {sum(q<1e-200 for _,q,_ in scores)} above 200'
        t(left+267,1322,note,28,'mono',GRAY,'m')
    t(96,1404,'X   /   '+('Log2 fold change' if volcano else 'Log10 mean normalized count'),33,'bold')
    t(2064,1404,'Y   /   '+('−log10 adjusted p   ·   log(1 + y) spacing' if volcano else 'Log2 fold change'),33,'bold',align='r')
    p.save('de-volcano.png' if volcano else 'de-ma.png',
           'Unshrunken estimates   /   Values outside the axes appear at the edges. The interaction and pooled time-specific tests use separate BH corrections.')


def diagnostics(data):
    p=Plate(16,'Model diagnostics','Dispersion and sample influence',
            'Dispersion describes variability beyond simple counting noise. Cook’s distance flags observations that can strongly affect a fitted model.',1550)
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
    dot(p,225,1360,7,'#868581')
    t(249,1360,'Final gene estimates',31)
    p.line(717,1360,769,1360,INK,5)
    t(790,1360,'Parametric trend',31)
    p.line(1270,385,1270,1433)
    t(1330,455,'B /   INFLUENCE CHECK',30,'bold')
    flags=[r for r in data if r['x']['cook_flag']=='TRUE']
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
        p.line(1555,y,1555+v*350/650,y,INK,13)
        t(2064,y,f'{v:.1f}',32,'mono',align='r')
    p.line(1330,1224,2064,1224)
    t(1330,1290,'Retain all 16 libraries.',34,'bold')
    t(1330,1355,'Check KLF5 in the planned omission fits.',32,maxw=734)
    p.save('de-diagnostics.png','All 17,845 genes   /   The diagnostic compares each gene’s maximum Cook’s distance with 5.316. Flags do not change the discovery list.')


def heatmap(data):
    p=Plate(17,'Selected profiles','Expression patterns across the 16 libraries',
            'Rows show relative expression within each gene. The two panels illustrate how the choice of ranking changes which genes stand out.',1900)
    t=p.text
    m=design()
    ids=[r['run'] for r in m]
    selected=[r for r in data if hit(r)]
    first=sorted(selected,key=lambda r:(-abs(float(r['a']['stat'])),r['gene_id']))[:12]
    second=sorted(selected,key=order)[:8]
    blocks=groups()
    scale=lambda v:tuple([round(236-202*(max(-2,min(2,v))+2)/4)]*3)
    t(96,451,'A /   12 LARGEST ABSOLUTE WALD STATISTICS',29,'bold')
    t(2064,451,'INTERACTION',29,'bold',align='r')
    t(96,536,'Gene',31,color=GRAY)
    t(2064,536,'Log2',30,'mono',GRAY,'r')
    def start(j):
        return 399+370*j
    for j,key in enumerate(blocks):
        label=key.replace('HCI2509','HCI-2509').replace('_','   ')+' h'
        t(start(j)+166,536,label,31,'bold',align='m')
        for k,run in enumerate(blocks[key]):
            x=start(j)+84*k+40
            t(x,589,run[-3:],26,'mono',GRAY,'m')
            dot(p,x,632,8,INK,m[ids.index(run)]['lane']=='2')
    for row,r in enumerate(first+second):
        y=685+45*row+(100 if row>=12 else 0)
        t(96,y,r['symbol'],30,'bold',maxw=275)
        t(2064,y,f"{float(r['a']['log2FC']):+.2f}",31,'mono',align='r')
        log=[math.log2(x+1) for x in r['v']]
        mu,s=mean(log),stdev(log)
        for j,key in enumerate(blocks):
            for k,run in enumerate(blocks[key]):
                x=start(j)+k*84
                p.draw.rectangle((x,y-20,x+80,y+20),fill=scale((log[ids.index(run)]-mu)/s))
    t(96,1256,'B /   8 LARGEST ABSOLUTE APEGLM ESTIMATES',29,'bold')
    for i in range(330):
        p.line(220+i,1720,220+i,1747,scale(i/329*4-2),1)
    t(96,1734,'−2 SD',29,'mono')
    t(576,1734,'+2 SD',29,'mono')
    t(2064,1734,'Filled   /   lane 1       Open   /   lane 2       Run prefix   /   SRR6127',29,'mono',GRAY,'r')
    p.save('de-heatmap.png','Row z-scores of log2(normalized count + 1), capped at ±2 SD. Right column shows unshrunken effects. Selection uses the same data as the test.')


if __name__=='__main__':
    data=audit()
    examples(data)
    panels(data,False)
    panels(data,True)
    diagnostics(data)
    heatmap(data)
