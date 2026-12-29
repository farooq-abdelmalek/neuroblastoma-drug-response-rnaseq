"""Figures 20–22. Reactome overview, running enrichment and shared genes."""
import contextlib
import io
import itertools
import math
import tempfile
from pathlib import Path

from figure_style import Plate, BLUE, RUST, INK, GRAY, GRID, NEUTRAL, marker
from review_enrichment import DIR, FOCUS, review, read, require, prepare


def overview(rows,s):
    p = Plate(20,'Reactome enrichment','Where do pathway genes cluster?',
              'The ranking follows the change in the drug-to-control ratio from 4 h to 24 h. Each row represents one gene set.',
              height=1550,title_size=82)
    t = p.text
    p.line(690,430,690,1384)
    t(96,452,'A /  ALL PATHWAYS',32,'bold')
    for i,(k,label,color) in enumerate([('tested','tested',INK),('significant','at 5% exploratory FDR',INK),
                                        ('positive','positive enrichment',RUST),('negative','negative enrichment',BLUE)]):
        y = 566+220*i
        t(91,y,f'{s[k]:,}',94,'title',color)
        t(96,y+84,label,37,maxw=540)
        if i!=3:
            p.line(96,y+138,632,y+138)
    t(746,452,'B /  FOUR LOWEST ADJUSTED P VALUES PER DIRECTION',31,'bold',maxw=1310)
    t(746,540,'Reactome pathway',30,'bold',GRAY)
    t(1555,540,'Normalized score',30,'bold',GRAY,'m')
    t(2064,540,'Adjusted P',30,'bold',GRAY,'r')
    def x(v):
        return 1555+round(v*78)
    for tick in range(-3,4):
        p.line(x(tick),586,x(tick),1313,GRAY if not tick else GRID)
        t(x(tick),1354,tick,29,'mono',GRAY,'m')
    compact = {'Cotranslational targeting of proteins to the endoplasmic reticulum':'Cotranslational targeting to ER',
               'Class A/1 (Rhodopsin-like receptors)':'Rhodopsin-like receptors',
               'Constitutive Signaling by Aberrant PI3K in Cancer':'Aberrant PI3K signaling in cancer',
               'Downstream signaling of activated FGFR1':'Downstream FGFR1 signaling'}
    for j,(sign,col) in enumerate([(1,RUST),(-1,BLUE)]):
        subset = [r for r in rows if float(r['NES'])*sign>0 and float(r['padj'])<=.05][:4]
        for i,r in enumerate(subset):
            y = 625+377*j+89*i
            v,q = float(r['NES']),float(r['padj'])
            require(abs(v)<3,'Check score scale')
            t(746,y,compact.get(r['name'],r['name']),33,maxw=545)
            p.line(x(0),y,x(v),y,col,6)
            marker(p,x(v),y,col,square=sign<0,size=12)
            t(2064,y,f'{q:.2e}' if q<.001 else f'{q:.4f}',34,'mono',align='r')
    p.line(746,949,2064,949)
    p.save('pathway-overview.png',
           f"Pathways share genes. The {s['significant']} significant sets form {s['components']} connected groups under the overlap rule. Some labels are shortened.")


def curves(rows,s,folder):
    p = Plate(21,'Reactome enrichment','Two pathways near the positive end',
              'Each tick marks a pathway gene. Members up to the peak form the leading edge and contribute to positive enrichment.',
              height=1670,title_size=82)
    t = p.text
    ranks = read(folder/'ranking.tsv')
    n = len(ranks)
    members = read(folder/'membership.tsv')
    def x(i):
        return round(837+1225*i/n)
    for j,k in enumerate(FOCUS):
        r, = [v for v in rows if v['pathway']==k]
        group = {v['gene_id'] for v in members if v['pathway']==k}
        w = math.fsum(abs(float(v['stat'])) for v in ranks if v['gene_id'] in group)
        steps = [abs(float(v['stat']))/w if v['gene_id'] in group else -1/(n-len(group)) for v in ranks]
        walk = list(itertools.accumulate(steps,initial=0.))
        peak = s['peaks'][k]['rank']
        require(max(walk)==walk[peak] and abs(walk[peak]-float(r['ES']))<1e-10
                and min(walk)>-.20 and max(walk)<.6 and abs(walk[-1])<1e-9,'Curve differs')
        top = 444+533*j
        def y(v):
            return round(top+282-354*v)
        t(96,top+9,('A' if not j else 'B')+' /  '+('G2/M CHECKPOINTS' if not j else 'TP53 TRANSCRIPTIONAL REGULATION'),
          32,'bold',maxw=620)
        t(91,top+138,f"{float(r['NES']):+.2f}",96,'title',RUST)
        t(96,top+225,'Normalized enrichment score',35,maxw=615)
        for i,(label,val) in enumerate([('Adjusted P',f"{float(r['padj']):.2e}"),
                                        ('Leading edge',f"{r['leading_n']} of {r['size']}"),
                                        ('Peak rank',f"{peak:,}")]):
            t(96,top+309+58*i,label,33,'text',GRAY)
            t(693,top+309+58*i,val,35,'mono',align='r')
        t(837,top+9,'Running enrichment score',31,'bold')
        for tick in (-.2,0,.2,.4,.6):
            p.line(x(0),y(tick),x(n),y(tick),GRAY if tick==0 else GRID)
            t(805,y(tick),f'{tick:.1f}',28,'mono',GRAY,'r')
        p.line(x(peak),y(walk[peak]),x(peak),top+447,RUST,2)
        for i,v in enumerate(ranks,1):
            if v['gene_id'] in group:
                p.line(x(i),top+391,x(i),top+447,RUST if i<=peak else GRAY,2)
        # Between hits the score decreases linearly. Keep both sides of each jump.
        vertices = sorted({0,n,peak}|{i+d for i,v in enumerate(ranks) if v['gene_id'] in group for d in (0,1)})
        for start,end,col in ((0,peak,RUST),(peak,n,INK)):
            p.draw.line([(x(i),y(walk[i])) for i in vertices if start<=i<=end],fill=col,width=5,joint='curve')
        marker(p,x(peak),y(walk[peak]),RUST,size=12)
    p.line(96,930,2064,930)
    t(837,1480,'Most positive',31,'bold',RUST)
    t(1450,1480,f'{n:,} ranked genes',30,'mono',GRAY,'m')
    t(2064,1480,'Most negative',31,'bold',align='r')
    p.save('pathway-curves.png',
           'A positive interaction means a higher drug-to-control ratio at 24 h than at 4 h. RNA enrichment alone cannot establish pathway activation.')


def shared(rows,s):
    p = Plate(22,'Shared leading-edge genes','One interaction, different responses',
              'The two leading edges share 16 genes. Each pair of points compares HCI-2509 with DMSO at two harvests.',
              height=1710,title_size=82)
    t = p.text
    edges = [int(next(r for r in rows if r['pathway']==k)['leading_n']) for k in FOCUS]
    genes = sorted([g for g in read(DIR/'focal.tsv') if g['G2M']==g['TP53_set']=='1'],
                   key=lambda r:-float(r['interaction']))
    require(len(genes)==s['shared_leading']==16,'Review shared genes')
    p.line(763,426,763,1540)
    t(96,455,'A /  LEADING EDGES',32,'bold')
    t(91,576,s['unique_leading'],106,'title')
    t(96,664,'distinct genes across both sets',35,maxw=620)
    for i,(label,count) in enumerate([('G2/M only',edges[0]-len(genes)),('In both',len(genes)),
                                      ('TP53 set only',edges[1]-len(genes))]):
        y = 776+i*78
        t(96,y,label,36)
        t(696,y,count,40,'mono',align='r')
    p.line(96,1015,696,1015)
    t(96,1091,'CDK2',51,'title')
    c, = [r for r in genes if r['symbol']=='CDK2']
    for i,(hour,key,col) in enumerate([('4 h','h4',BLUE),('24 h','h24',RUST)]):
        t(96,1180+69*i,hour+' ratio',36,'bold',col)
        t(696,1180+69*i,f"{2**float(c[key]):.2f}",40,'mono',col,'r')
    for i,line in enumerate(['At 4 h the estimate was below','control. By 24 h it was close to','control, giving a positive interaction.']):
        t(96,1367+i*52,line,35,maxw=612)
    t(825,455,'B /  SHARED GENES',32,'bold')
    for x,label,col,square in [(1560,'4 h',BLUE,False),(1810,'24 h',RUST,True)]:
        marker(p,x,455,col,square=square,size=12)
        t(x+30,455,label,33,'bold',col)
    def x(v):
        return round(1560+665*v)
    for v in [-.6,-.3,0,.3,.6]:
        p.line(x(v),541,x(v),1417,INK if v==0 else GRID)
        t(x(v),1459,f'{v:.1f}',30,'mono',GRAY,'m')
    for i,g in enumerate(genes):
        a,b = float(g['h4']),float(g['h24'])
        require(-.72<a<b<.72,'Check axis range')
        y = 568+i*55
        t(825,y,g['symbol'],33,'bold' if g['symbol']=='CDK2' else 'text')
        p.line(x(a),y,x(b),y,NEUTRAL,5)
        marker(p,x(a),y,BLUE,size=10)
        marker(p,x(b),y,RUST,square=True,size=10)
    t(1560,1533,'Drug versus control  /  log2 fold change',34,'bold',align='m',maxw=980)
    p.save('pathway-shared.png',
           'Zero means equal expression relative to control. Points show estimates only. Selection on the interaction favors genes with a change over time.')


if __name__=='__main__':
    s = review()
    rows = read(DIR/'results.tsv')
    overview(rows,s)
    with tempfile.TemporaryDirectory() as temp, contextlib.redirect_stdout(io.StringIO()):
        prepare(Path(temp))
        curves(rows,s,Path(temp))
    shared(rows,s)
