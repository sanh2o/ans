"""Regenerate both vector figures using Python 3 and ReportLab."""
from pathlib import Path
import csv, math, json
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
ROOT=Path(__file__).resolve().parents[1]
data=list(csv.DictReader((ROOT/'data/noon-2026.csv').open()))
plan=json.loads((ROOT/'data/plan-results.json').read_text())
ink='#213e33'; muted='#4b6359'; grid='#d6ded7'; band='#e4ece3'; orange='#a05016'; red='#9d5951'
def label(c,x,y,s,size=9,color=muted):
    c.setFillColor(HexColor(color));c.setFont('Helvetica',size);c.drawString(x,y,s)
def line(c,x,y,X,Y,color=grid,width=.6):
    c.setLineWidth(width);c.setStrokeColor(HexColor(color));c.line(x,y,X,Y)
def poly(c,points,fill,stroke=None):
    p=c.beginPath();p.moveTo(*points[0])
    for pt in points[1:]:p.lineTo(*pt)
    p.close();c.setFillColor(HexColor(fill));c.setStrokeColor(HexColor(stroke or fill));c.drawPath(p,fill=1,stroke=bool(stroke))
def annual():
    c=canvas.Canvas(str(ROOT/'paper/annual.pdf'),pagesize=(500,181),invariant=1)
    x=lambda i:32+i*(457/364)
    y=lambda n:31+(n+18)*2.17
    poly(c,[(x(0),y(-15)),(x(364),y(-15)),(x(364),y(15)),(x(0),y(15))],band)
    for n in [-15,0,15,30,45]:
        line(c,x(0),y(n),x(364),y(n)); label(c,6,y(n)-3,str(n))
    for i,d in enumerate(data):
        if i==0 or d['date_IST'].endswith('-01'):
            label(c,x(i)-4,13,d['date_IST'][5:7],8)
    hi=[(x(i),y(float(d['north_m_H66']))) for i,d in enumerate(data)]
    lo=[(x(i),y(float(d['north_m_H59_82']))) for i,d in enumerate(data)]
    poly(c,hi+list(reversed(lo)),'#ecd0b3')
    for i in range(1,len(data)):
        line(c,x(i-1),y(float(data[i-1]['north_m_H61'])),x(i),y(float(data[i]['north_m_H61'])),ink,1.5)
    label(c,32,170,'Northward displacement (m)',10,ink);label(c,398,13,'',8)
    label(c,30,0,'Month in 2026',8);label(c,290,169,'Height range 59.82-66 m',9,orange)
    c.save()
def section():
    c=canvas.Canvas(str(ROOT/'paper/section.pdf'),pagesize=(500,206),invariant=1)
    x=lambda n:45+7.7*n
    y=lambda h:28+2.28*h
    b=plan['box_m']
    for h in [0,15,30,45,60]:
        line(c,x(0),y(h),x(50),y(h));label(c,19,y(h)-3,str(h))
    for d in [0,10,20,30,40,50]:
        label(c,x(d)-4,14,str(d))
    for H in [59.82,66]:
        row=next(s for s in plan['solstice_examples'] if s['height_m']==H)
        end=-(row['endpoint_px'][1]-162)*plan['metres_per_pixel']
        line(c,x(0),y(H),x(end),y(0),orange,1)
    line(c,x(0),y(61),x(41.48369),y(0),ink,1.6)
    for key in ['south','north']:
        n=b[key];c.setDash(3,2);line(c,x(n),y(0),x(n),y(45),red);c.setDash()
    line(c,x(b['south']),y(0),x(b['north']),y(0),red,3)
    label(c,x(b['south'])-13,139,'Shrine screening interval',9,red)
    label(c,45,190,'Height above courtyard datum (m)',10,ink)
    label(c,45,1,'Distance north of apex ground centre (m)',8)
    label(c,302,177,'Central ray: 61 m',9,ink);label(c,302,163,'Outer rays: 59.82 and 66 m',9,orange)
    c.save()
annual();section()
def overview():
    c=canvas.Canvas(str(ROOT/'paper/plan.pdf'),pagesize=(500,162),invariant=1)
    s=2.04
    x=lambda e:126+s*e
    y=lambda n:44+s*n
    for n in range(-10,51,10):
        line(c,65,y(n),187,y(n))
    for e in range(-20,21,10):
        line(c,x(e),9,x(e),149)
    a=math.radians(20)
    poly(c,[(x(e*math.cos(a)-n*math.sin(a)),y(e*math.sin(a)+n*math.cos(a))) for e,n in [(-15,-15),(15,-15),(15,15),(-15,15)]],'#839787')
    b=plan['box_m'];poly(c,[(x(b[e]),y(b[n])) for e,n in [('west','south'),('east','south'),('east','north'),('west','north')]],'#eadbd0',red)
    c.setDash(2,2);line(c,x(0),y(0),x(0),y(41.48),ink);c.setDash()
    for n,t in [(41.48,'December apex projection, 41.5 m north'),(29,'Northern shrine screening area'),(0,'Centre of the square tower base'),(-13.69,'June apex projection, 13.7 m south')]:
        if n!=29:
            c.setFillColor(HexColor(orange if n else ink));c.circle(x(0),y(n),3,fill=1,stroke=0)
        start=x(b['east']) if n==29 else x(0)+4
        line(c,start,y(n),229,y(n),muted)
        label(c,236,y(n)-3,t,10,ink)
    label(c,23,139,'N',10,ink);line(c,27,115,27,135,ink,1);line(c,27,135,24,129,ink,1);line(c,27,135,30,129,ink,1)
    line(c,18,15,18+s*10,15,ink,2);label(c,17,23,'10 m',8)
    c.save()
overview()
