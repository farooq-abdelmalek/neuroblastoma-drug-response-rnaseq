"""Figure 18. Full-model discoveries and leave-one-library-out KLF5 effects."""
import json
from figure_style import Plate, marker, ROOT, GRAY, GRID, BLUE, RUST, INK

base = ROOT/'metadata/omission'
stats = json.loads((base/'summary.json').read_text())['statistics']
calls = json.loads((base/'retention.json').read_text())['by_number_of_calls']
s = stats['interaction']
k = stats['KLF5']
full = k['summary']['baseline']
omitted = k['summary']['largest_shift_run']
p = Plate(18,'Sensitivity analysis','How much does one library matter?',
          'Each refit omits one of 16 libraries. The interaction measures how the drug effect changes from 4 h to 24 h.',
          height=1610, title_size=88)
p.text(96,452,'A /  ORIGINAL DISCOVERIES',32,'bold')
p.text(886,452,'B /  KLF5 INTERACTION',32,'bold')
p.line(810,425,810,1446)
p.text(96,536,f"{s['primary']:,} genes in the full model",40,'title')
for y,n,line1,line2 in [
    (680,s['complete_no_reversal'],'retained the same sign','in all 16 refits.'),
    (990,calls[16],'met the adjusted P ≤ 0.05','threshold in all 16 refits.')]:
    p.text(92,y,f'{n:,}',108,'title')
    p.text(750,y+15,f"{100*n/s['primary']:.2f}%",42,'mono',GRAY,align='r')
    p.line(96,y+81,750,y+81)
    p.text(96,y+145,line1,40)
    p.text(96,y+200,line2,40)
p.line(96,1260,750,1260)
p.text(96,1330,'One sign reversal. One gene lacked',35,'text',GRAY)
p.text(96,1383,'an estimate in a single refit.',35,'text',GRAY)
p.text(886,534,'Omitted library',29,'bold',GRAY)
p.text(2064,534,'log2 interaction',29,'bold',GRAY,'r')
def x(v):
    return round(1180+((v+3)/3)*736)
for tick in (-3,-2,-1,0):
    p.line(x(tick),570,x(tick),1335,GRID if tick else GRAY)
    p.text(x(tick),1372,str(tick).replace('-','−'),30,'mono',GRAY,'m')
for i,(run,v) in enumerate(k['estimates'].items()):
    y = 597+i*47
    special = run==omitted
    c = RUST if special else BLUE
    p.text(886,y,run,30,'mono',c if special else INK)
    p.line(x(full),y,x(v),y,c,4)
    marker(p,x(v),y,c,square=special,size=11 if special else 9)
    p.text(2064,y,f'{v:.2f}'.replace('-','−'),30,'mono',c if special else INK,'r')
p.line(x(full),570,x(full),1335,INK,3)
p.text(886,1440,f'Vertical line at −{abs(full):.2f} marks the full model. The square marks the largest shift.',30,'text',GRAY,maxw=1178)
p.save('omission-stability.png','These refits share most of their samples. They measure sensitivity to individual libraries and provide no independent replication.')
