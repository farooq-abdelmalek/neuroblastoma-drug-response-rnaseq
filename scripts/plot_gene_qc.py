"""Figures 10-12. Render only the audited Phase 8 sample summaries."""
from PIL import ImageColor
from statistics import median, correlation
from figure_style import Plate, GRAY, INK, PAPER, LINE, BLUE, GRID, marker
from review_gene_qc import load, check

GROUPS = [('DMSO',4),('DMSO',24),('HCI2509',4),('HCI2509',24)]
LABELS = ['DMSO   4 h','DMSO   24 h','HCI-2509   4 h','HCI-2509   24 h']


def dot(p,x,y,lane,r=11):
    p.draw.ellipse((x-r,y-r,x+r,y+r),fill=INK if lane==1 else PAPER,outline=INK,width=4)


def legend(p,x,y):
    for i in [1,2]:
        dot(p,x,y,i,12)
        p.text(x+29,y,'Lane '+str(i),31)
        x+=188


def pca(rows, evidence):
    assert len(rows) == 16
    p = Plate(10, 'Sample structure', 'Expression profiles by treatment and time',
              'DMSO controls overlap at 4 and 24 hours. The HCI-2509 libraries form two groups by exposure time.',
              1740, title_size=82)
    t = p.text
    t(96,452,'A /   PRINCIPAL COMPONENTS',32,'bold')
    t(2064,452,'500 most variable coding genes',32,color=GRAY,align='r')
    v = evidence['variance']
    t(96,541,f"PC2   /   {float(v[1]['top500_pct']):.2f}%",32,'mono')
    for x,label,square in [(1090,'4 h',0),(1320,'24 h',1)]:
        for i in [0,1]:
            marker(p,x+35*i,541,INK,square,i,11)
        t(x+65,541,label,32)
    p.line(1530,518,1530,564)
    for x,label,hollow in [(1600,'Lane 1',0),(1850,'Lane 2',1)]:
        for i in [0,1]:
            marker(p,x+35*i,541,INK,i,hollow,11)
        t(x+65,541,label,32)
    X = lambda x: 846+x*49
    Y = lambda y: 881-y*49
    for x in range(-10,21,5):
        p.line(X(x),Y(6),X(x),Y(-11),LINE if x==0 else GRID,2)
        t(X(x),1470,x,30,'mono',GRAY,'m')
    for y in (5,0,-5,-10):
        p.line(X(-13),Y(y),X(24),Y(y),LINE if y==0 else GRID,2)
        t(177,Y(y),y,30,'mono',GRAY,'r')
    t(1115,1540,f"PC1   /   {float(v[0]['top500_pct']):.2f}%",33,'mono',align='m')
    for x,y,title,sub,color in [(488,697,'DMSO','4 h and 24 h',INK),
                                (927,1300,'HCI-2509','4 h',BLUE),
                                (1440,730,'HCI-2509','24 h',BLUE)]:
        t(x,y,title,43,'title',color)
        t(x,y+49,sub,33,'text',GRAY)
    for r in rows:
        x,y = r['pca500'][:2]
        marker(p,X(x),Y(y),BLUE if r['group'][0]=='HCI2509' else INK,
               r['hours']==24,r['lane']==2,9 if r['hours']==4 else 8)
    p.draw.rectangle((1350,982,2064,1427),fill=PAPER)
    p.line(1350,982,2064,982,INK)
    t(1350,1036,'B /   CHECK WITH ALL 17,845 GENES',31,'bold')
    t(1350,1100,'Axis',31,color=GRAY)
    t(1770,1100,'Variance',31,color=GRAY,align='r')
    t(2064,1100,'Score |r|',31,color=GRAY,align='r')
    for j in range(2):
        y = 1167+70*j
        u,w = ([r[key][j] for r in rows] for key in ('pca500','pca_all'))
        t(1350,y,f'PC{j+1}',36,'mono')
        t(1770,y,f"{float(v[j]['all_pct']):.2f}%",36,'mono',align='r')
        t(2064,y,f'{abs(correlation(u,w)):.3f}',36,'mono',align='r')
    t(1350,1320,'|r| measures agreement between the two',32,color=GRAY)
    t(1350,1365,'sets of sample scores for each axis.',32,color=GRAY)
    p.save('sample-pca.png','Each point is one library. Both axes use equal units. The interaction test evaluates whether the drug response changes over time.')


def heatmap(rows,a,idx):
    p=Plate(11,'Sample similarity','Similarity across all 16 libraries',
            'Pearson correlations across 17,845 coding genes after blind variance stabilization. Darker blue indicates closer agreement.',1700,title_size=82)
    t=p.text
    t(96,450,'A /   CORRELATION BY LIBRARY',30,'bold')
    t(1257,450,'RUN SUFFIX',28,'mono',GRAY,'r')
    legend(p,1430,450)
    C=a['matrices']['correlation']
    def shade(r):
        w=max(0,min(1,(r-.970)/.026))
        return tuple(round(a+(b-a)*w) for a,b in zip((233,236,235),ImageColor.getrgb(BLUE)))
    def start(i):
        return 58*i+9*(i//4)
    for k,i in enumerate(idx):
        x,y=304+start(k),574+start(k)
        label=rows[i]['run'][-3:]
        t(x+27,526,label,26,'mono',align='m')
        t(274,y+27,label,28,'mono',align='r')
        dot(p,188,y+27,rows[i]['lane'],9)
        if k%4==0:
            t(96,y+27,'ABCD'[k//4],34,'bold')
        for l,j in enumerate(idx):
            xx=304+start(l)
            if i==j:
                p.line(xx+12,y+12,xx+42,y+42,LINE,3)
            else:
                p.draw.rectangle((xx,y,xx+54,y+54),fill=shade(C[i][j]))
    p.line(1340,500,1340,1525)
    t(1410,556,'B /   MEDIAN WITHIN GROUP',30,'bold')
    for n,label in enumerate(LABELS):
        ii=idx[n*4:n*4+4]
        m=median(C[i][j] for i in ii for j in ii if i<j)
        y=665+95*n
        t(1410,y,'ABCD'[n],34,'bold')
        t(1480,y,label,33)
        t(2064,y,f'{m:.4f}',34,'mono',align='r')
    t(1410,1040,'Six distinct pairs per group.',31,color=GRAY)
    p.line(1410,1100,2064,1100)
    t(1410,1170,'C /   PEARSON  r',30,'bold')
    for k in range(651):
        p.line(1410+k,1230,1410+k,1272,shade(.970+.026*k/650),1)
    for k,align in [(0,'l'),(325,'m'),(650,'r')]:
        t(1410+k,1319,f'{.970+.026*k/650:.3f}',30,'mono',GRAY,align)
    t(1410,1423,'The scale spans a narrow range.',32)
    t(1410,1481,'Slashes mark self-comparisons.',32)
    p.save('sample-correlation.png','Run labels omit SRR6127. Rows and columns follow the same group and lane order. High correlations can coexist with group differences.')


def composition(rows,idx):
    p=Plate(12,'Library composition','A larger share for the top 100 genes',
            'At 24 h, all four treated libraries show higher concentration and fewer detected coding genes across both lanes.',1680,title_size=82)
    t=p.text
    t(96,450,'A /   LIBRARY',29,'bold')
    legend(p,1698,450)
    specs=[
        ('top100_coding_pct','B /   TOP 100 SHARE',571,20,28,'20%','28%',2),
        ('coding_positive','C /   DETECTED',965,14700,15700,'14,700','15,700',0),
        ('norm_median','D /   MEDIAN',1359,210,250,'210','250',1),
        ('norm_q90','E /   90TH PERCENTILE',1725,2050,2300,'2,050','2,300',0)]
    t(96,532,'Condition',29,color=GRAY)
    t(513,532,'Run',29,color=GRAY,align='r')
    for key,label,x,lo,hi,left,right,dp in specs:
        t(x,532,label,28,'bold',maxw=338)
        t(x,598,left,26,'mono',GRAY)
        t(x+200,598,right,26,'mono',GRAY,'r')
    for k,i in enumerate(idx):
        r=rows[i]
        y=671+k*53+(k//4)*23
        if k%4==0:
            p.line(96,y-37,2064,y-37,LINE)
            t(96,y,LABELS[k//4],33,'bold',BLUE if r['group'][0]=='HCI2509' else INK)
        t(513,y,r['run'][-3:],31,'mono',align='r')
        for key,label,x,lo,hi,left,right,dp in specs:
            value=r[key]
            if not lo<=value<=hi:
                raise ValueError('Update plot limits')
            p.line(x,y,x+200,y)
            marker(p,x+200*(value-lo)/(hi-lo),y,BLUE if r['group'][0]=='HCI2509' else INK,hollow=r['lane']==2)
            t(x+335,y,f'{value:,.{dp}f}'+('%' if key.startswith('top') else ''),28,'mono',align='r')
    p.save('gene-composition.png','Run prefix SRR6127   /   B and C use rounded coding counts above zero. D and E summarize normalized counts across all 17,845 genes.')


if __name__=='__main__':
    data=load()
    samples=check(data)
    order=sorted(range(len(samples)),key=lambda i:(GROUPS.index(samples[i]['group']),samples[i]['lane'],i))
    pca(samples,data)
    heatmap(samples,data,order)
    composition(samples,order)
