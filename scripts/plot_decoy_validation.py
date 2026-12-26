"""Plot distinct-template endpoints from the paired simulated-read challenge."""
from challenge_results import load, verify
from figure_style import Plate, GRAY, INK, SAGE


def main():
    rows=verify(load('chr22_challenge'))
    p=Plate(5,'Known-origin simulation','Two decoy sets catch different errors',
            'Four references received the same 50-base reads. Each row compares the same simulated source positions.',1750)
    t=p.text
    cols=(872,1162,1452,1742,2064)
    t(96,452,'A /   GENOMIC READS MAPPED TO TRANSCRIPTS',29,'bold')
    t(2064,452,'LOWER IS BETTER',29,'mono',GRAY,'r')
    t(96,536,'Source region',32,'bold')
    t(520,536,'Read',32,'bold')
    for x,label in zip(cols,['n','No decoys','MashMap 2','minimap2','Combined']):
        t(x,536,label,32,'bold',align='r')
    for j,(group,label) in enumerate([('mash_only','MashMap only'),('mini_only','minimap2 only'),
                                       ('shared','Both sets'),('outside','Neither set')]):
        y=626+150*j
        p.line(96,y-53,2064,y-53)
        t(96,y+30,label,38,'text',maxw=410)
        for k,kind in enumerate(('clean','one_sub')):
            yy=y+61*k
            n,vals=rows[group,kind,'distinct']
            t(520,yy,['Clean','1 change'][k],32,color=GRAY)
            t(cols[0],yy,f'{n:,}',32,'mono',GRAY,'r')
            for x,v in zip(cols[1:],vals):
                t(x,yy,f'{v/n:.2%}',38,'mono',SAGE if v==min(vals) else INK,'r')
    p.line(96,1180,2064,1180,INK)
    t(96,1240,'B /   TRANSCRIPT READS RETAINED',29,'bold')
    t(2064,1240,'HIGHER IS BETTER',29,'mono',GRAY,'r')
    for k,kind in enumerate(('clean','one_sub')):
        n,vals=rows['transcript',kind,'distinct']
        y=1337+76*k
        t(96,y,['Clean reads','One substitution'][k],36)
        t(cols[0],y,f'{n:,}',32,'mono',GRAY,'r')
        for x,v in zip(cols[1:],vals):
            t(x,y,f'{v:,}',38,'mono',SAGE if v==max(vals) and min(vals)!=max(vals) else INK,'r')
    p.line(96,1483,2064,1483)
    t(96,1543,'Green marks the lowest error rates or highest retention. All four references retained every clean transcript control.',
      32,color=GRAY,maxw=1968)
    p.save('decoy-validation.png','Only distinguishable templates are shown. Equal sampling by region type prevents interpreting these rates as study-wide estimates.')


if __name__=='__main__':
    main()
