"""Build the two vector plots used by the paper from the archived CSV values."""
import csv
from pathlib import Path
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

ROOT = Path(__file__).resolve().parents[1]
INK, ACCENT, GRID = "#253e40", "#ad5e33", "#d3d3c5"
def read(name):
    with (ROOT/"data"/name).open(newline="") as stream:
        return list(csv.DictReader(stream))
def chart(name, points, xdomain, ydomain, xticks, yticks, xname, yname, band=None):
    plot = Canvas(str(ROOT/"paper"/name), pagesize=(460,155), invariant=True)
    def x(v): return 44+(v-xdomain[0])*403/(xdomain[1]-xdomain[0])
    def y(v): return 32+(v-ydomain[0])*96/(ydomain[1]-ydomain[0])
    if band:
        plot.setFillColor(HexColor("#f0dcc0"))
        plot.rect(x(band[0]),32,x(band[1])-x(band[0]),96,stroke=0,fill=1)
    plot.setFont("Helvetica",9)
    for v, label in yticks:
        plot.setStrokeColor(HexColor(GRID));plot.line(44,y(v),447,y(v))
        plot.setFillColor(HexColor(INK));plot.drawRightString(40,y(v)-3,label)
    for v, label in xticks:
        plot.drawCentredString(x(v),18,label)
    plot.drawCentredString(245,3,xname);plot.drawString(44,143,yname)
    path=plot.beginPath()
    for i,(a,b) in enumerate(points):
        if i: path.lineTo(x(a),y(b))
        else: path.moveTo(x(a),y(b))
    plot.setStrokeColor(HexColor(ACCENT));plot.setLineWidth(2);plot.drawPath(path)
    plot.save()

days=read("samrat-2026.csv")
profile=read("penumbra-profile.csv")
mean_width=sum(float(day["penumbra_full_mm"]) for day in days)/len(days)
chart("edge.pdf",[(float(r["edge_position_disc_radii"])*mean_width/2,100*float(r["visible_limb_darkened"])) for r in profile],
      (-80,80),(0,100),[(v,str(v)) for v in (-75,-50,-25,0,25,50,75)],[(v,str(v)) for v in (0,25,50,75,100)],
      "Distance from centre (mm)","Direct solar irradiance (% of unobstructed value)",(-15,15))
chart("correction.pdf",[(i,float(r["dial_minus_IST_min"])) for i,r in enumerate(days)],
      (0,364),(-45,-5),[(0,"Jan"),(59,"Mar"),(120,"May"),(181,"Jul"),(243,"Sep"),(304,"Nov"),(364,"Dec 31")],
      [(v,str(v)) for v in (-40,-30,-20,-10)],"Date in 2026","Dial minus Indian Standard Time (minutes)")
