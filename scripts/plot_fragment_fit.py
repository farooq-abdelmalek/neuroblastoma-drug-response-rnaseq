"""Figure 19. Original interaction calls and a post hoc example of changing uncertainty."""
import json
from figure_style import Plate, marker, GRAY, GRID, BLUE, RUST, INK
from review_fragment_fit import DEST, stored, review, KEYS, require

TP53 = 'ENSG00000141510.21'


def example():
    content,files = stored()
    hashes = json.loads(content)['sha256']
    primary = review.restore()
    review.verify_bytes(primary)
    data = {}
    for key in KEYS:
        for mean in (140,150,190):
            name = f'{mean}/fit/{key}.tsv'
            if mean==150:
                b = primary[review.TABLES[key]]
            else:
                b = files[name]
                require(review.sha(b)==hashes[name],'Changed example data')
            row, = [r for r in review.rows(b) if r['gene_id']==TP53]
            require(row['informative']=='TRUE','Missing example estimate')
            data[key,mean] = [float(row[k]) for k in ('lo95','log2FC','hi95','padj')]
    return data


def main():
    s = json.loads((DEST/'overlap.json').read_text())['interaction']
    data = example()
    p = Plate(19,'Sensitivity analysis','How much does fragment length matter?',
              'The same 16 libraries were analyzed with an assumed mean of 150 bp and two alternatives, 140 and 190 bp.',
              height=1610,title_size=82)
    t = p.text
    p.line(792,428,792,1443)
    t(96,451,'A /  ORIGINAL DISCOVERIES',32,'bold')
    t(96,540,f"{s['primary']:,} significant interactions",42,'title',maxw=640)
    t(96,603,'Across both alternative fits',35,'text',GRAY)
    for y,k,label in [(741,'same_sign_both','kept their direction'),(1010,'both','remained significant')]:
        t(91,y,f'{s[k]:,}',104,'title')
        t(732,y+12,f"{100*s[k]/s['primary']:.2f}%",43,'mono',GRAY,'r')
        t(96,y+92,label,40)
        p.line(96,y+147,732,y+147)
    t(96,1220,'Adjusted P ≤ 0.05 in',32,'bold')
    for i,(name,key) in enumerate([('140 bp only','only_140'),('190 bp only','only_190'),('Neither alternative','neither')]):
        t(96,1288+i*59,name,36)
        t(731,1288+i*59,s[key],36,'mono',align='r')
    t(854,451,'B /  TP53 EFFECTS AND 95% INTERVALS',32,'bold')
    t(854,534,'Assumed mean',30,'bold',GRAY)
    t(1440,534,'Effect (log2 scale)',32,'bold',GRAY,'m')
    t(2064,534,'Adjusted P',30,'bold',GRAY,'r')
    def x(v):
        return round(1090+(v+1.2)/3.2*740)
    for tick in (-1,0,1,2):
        for top in (603,866,1129):
            p.line(x(tick),top+32,x(tick),top+218,GRAY if tick==0 else GRID,3 if tick==0 else 2)
        t(x(tick),1392,str(tick).replace('-','−'),30,'mono',GRAY,'m')
    for j,(key,label) in enumerate([('h4','Drug effect at 4 h'),('h24','Drug effect at 24 h'),
                                    ('interaction','Interaction   /   24 h minus 4 h')]):
        top = 603+263*j
        t(854,top,label,34,'bold')
        for i,(m,col) in enumerate([(140,BLUE),(150,INK),(190,RUST)]):
            y = top+62+i*60
            low,v,high,q = data[key,m]
            require(-1.2<=low<=v<=high<=2,'Adjust plotting range')
            t(854,y,f'{m} bp',32,'mono',col)
            p.line(x(low),y,x(high),y,col,5)
            for u in (low,high):
                p.line(x(u),y-10,x(u),y+10,col,4)
            marker(p,x(v),y,col,square=m==190,hollow=m==140,size=11)
            t(2064,y,f'{q:.3f}' if q>=.001 else '<0.001',32,'mono',col,'r')
        if j<2:
            p.line(854,top+224,2064,top+224)
    t(854,1452,'Zero marks no effect. Intervals are pointwise Wald intervals.',31,'text',GRAY,maxw=1210)
    p.save('fragment-sensitivity.png',
           'TP53 illustrates a change in precision. The 4 h and 24 h tests share one multiple-testing correction. Interactions use a separate correction.')


if __name__=='__main__':
    main()
