#!/usr/bin/env python3
"""Rebuild the synthetic control diagram from the pilot fixture and archived report."""
import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
import index_pilot as pilot

INK, MUTED, BLUE, TEAL, ORANGE = '#132D40','#445C70','#126699','#087567','#B64A16'
ROOT=Path(__file__).resolve().parents[1]


def font(size,bold):
    for pair in [('segoeui.ttf','segoeuib.ttf'),('DejaVuSans.ttf','DejaVuSans-Bold.ttf')]:
        try:
            return ImageFont.truetype(pair[int(bold)],size)
        except OSError:
            pass
    raise RuntimeError('Install Segoe UI or DejaVu Sans to render this figure')


def main():
    report=json.loads((pilot.META/'pilot_result.json').read_text())['synthetic']
    counts=report['counts']
    total=report['processed']
    values=[int(counts['unique1']),int(counts['copy1']+counts['copy2']),report['decoy_fragments']]
    if sum(values)!=total or sum(values[:2])!=report['mapped'] or counts['similar1']!=0:
        raise ValueError('Pilot accounting changed. Review the figure.')
    tx,genome=pilot.fixture()
    read=genome[4000:4050]
    transcript=tx['similar1'][4000:4050]
    if [i for i in range(50) if read[i]!=transcript[i]]!=[24]:
        raise ValueError('The example no longer matches the test design')

    im=Image.new('RGB',(1800,1150),'white')
    d=ImageDraw.Draw(im)

    def label(x,y,s,size=32,color=INK,bold=False,anchor='lm',width=None):
        face=font(size,bold)
        if width and d.textlength(s,font=face)>width:
            raise ValueError(f'Label too wide: {s}')
        d.text((x,y),s,font=face,fill=color,anchor=anchor)

    label(80,60,'PHASE 6B     /     SYNTHETIC CONTROL',26,BLUE,True)
    label(1720,60,'Salmon 1.12.0',26,MUTED,False,'rm')
    label(80,135,'Why include a genomic decoy?',66,INK,True)
    label(80,211,'A read can resemble a transcript even when it comes from a different part of the genome.',34,MUTED,width=1640)
    d.rounded_rectangle((80,273,1720,648),radius=22,fill='#F1F6F9')
    label(120,320,'One simulated example',31,INK,True)
    label(898,320,'Bases 19–31 of 50',28,MUTED,False,'mm')
    label(1660,320,'Full read match',28,MUTED,False,'rm')
    d.line((120,358,1680,358),fill='#CEDCE4',width=2)
    rows=[('Genomic read',read,INK,''),('Similar transcript',transcript,BLUE,'49 / 50'),('Genomic decoy',read,ORANGE,'50 / 50')]
    for j,(name,seq,color,score) in enumerate(rows):
        y=416+85*j
        label(120,y,name,33,color,True,width=400)
        for i,base in enumerate(seq[18:31]):
            x=898+54*(i-6)
            if i==6:
                d.rounded_rectangle((x-24,y-31,x+24,y+31),radius=8,fill=color)
            label(x,y-1,base,36,'white' if i==6 else color,True,'mm')
        label(1660,y,score,37,color,True,'rm')
    label(80,704,'The decoy matches better. Salmon excludes this read from transcript abundance estimates.',33,INK,False,width=1640)
    label(80,805,f'Pilot results across {total:,} simulated reads',43,INK,True)
    x=80
    colors=[BLUE,TEAL,ORANGE]
    names=['Unique transcript','Identical pair combined','Classified as decoy']
    for i,(n,color,name) in enumerate(zip(values,colors,names)):
        right=x+round(1640*n/total)
        d.rectangle((x,864,right-1,936),fill=color)
        label((x+right)/2,898,f'{n/total:.1%}'.replace('.0%','%'),33,'white',True,'mm')
        x=right
        left=80+565*i
        d.rectangle((left,981,left+23,1004),fill=color)
        label(left+40,990,f'{n:,}  {name}',30,INK,True,width=473)
    d.line((80,1056,1720,1056),fill='#CEDCE4',width=2)
    label(80,1096,'The similar transcript received zero estimated reads. This test used no study samples.',29,MUTED,width=1640)
    im.save(ROOT/'docs/figures/decoy-control.png',optimize=True)


if __name__=='__main__':
    main()
