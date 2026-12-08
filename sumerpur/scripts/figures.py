"""Draw original vector figures from the numerical results. Requires reportlab."""
from pathlib import Path
import csv
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
root=Path(__file__).resolve().parents[1]
def rows(name):
    with (root/'data'/name).open() as f:return list(csv.DictReader(f))
def lab(c,x,y,s,size=9,colour='#273f40'):
    c.setFillColor(HexColor(colour));c.setFont('Helvetica',size);c.drawString(x,y,s)
def line(c,x,y,X,Y,col,width=.6):
    c.setStrokeColor(HexColor(col));c.setLineWidth(width);c.line(x,y,X,Y)
teal='#22656a';clay='#ba793c';grid='#d3dbd5'
def bars():
    c=canvas.Canvas(str(root/'paper/seasonal.pdf'),pagesize=(480,170),invariant=1)
    Y=lambda v:32+v/10.5
    for v in (0,300,600,900,1200):
        line(c,32,Y(v),473,Y(v),grid);lab(c,3,Y(v)-3,str(v),8)
    years=[r for r in rows('window-checks.csv') if r['window']=='June–September']
    for i,r in enumerate(years):
        x=42+54*i
        for j,(key,col) in enumerate([('power_mm',teal),('imd_mm',clay)]):
            c.setFillColor(HexColor(col));c.rect(x+j*16,32,14,Y(float(r[key]))-32,fill=1,stroke=0)
        lab(c,x,18,r['year']);lab(c,x,6,{'high':'high','low':'low','unverified':'—'}[r['nest_signal']],8)
    lab(c,32,157,'June–September rainfall (mm)');lab(c,300,157,'NASA POWER',9,teal);lab(c,392,157,'IMD grid',9,clay)
    c.save()
def errors():
    c=canvas.Canvas(str(root/'paper/hindcasts.pdf'),pagesize=(480,157),invariant=1)
    data=rows('hindcasts.csv');X=lambda i:35+18*i;Y=lambda v:25+v*.127
    for v in (0,300,600,900):
        line(c,33,Y(v),470,Y(v),grid);lab(c,4,Y(v)-3,str(v),8)
    for key,col,w in [('actual_mm',teal,2.1),('climatology_mm','#718474',1.2),('recent_mean_mm','#5d658d',1.2),('weather_mm','#ae543c',1.2)]:
        for i in range(1,len(data)):line(c,X(i-1),Y(float(data[i-1][key])),X(i),Y(float(data[i][key])),col,w)
    for i in (0,5,10,15,20,24):lab(c,X(i)-8,10,data[i]['year'],8)
    for x,t,col in [(32,'POWER rainfall',teal),(130,'All prior years','#718474'),(231,'Prior 10 years','#5d658d'),(333,'May-weather model','#ae543c')]:lab(c,x,146,t,9,col)
    c.save()
bars();errors()
