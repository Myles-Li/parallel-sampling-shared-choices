"""Vector figure for the paper. No external data."""
import math
from pathlib import Path
import reportlab
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

def curve(x):
    t=2*math.cos(x)
    u=(2*math.sin(x)-t*x)/math.pi
    return ((t*t*x+2*(math.pi-x)-math.sin(2*x))/math.pi-u*u)/4,u/2

fonts=Path(reportlab.__file__).parent/"fonts"
pdfmetrics.registerFont(TTFont("Chart",str(fonts/"Vera.ttf")))
pdfmetrics.registerFont(TTFont("ChartBold",str(fonts/"VeraBd.ttf")))
c=Canvas("frontier.pdf",pagesize=(444,151),invariant=1,initialFontName="Chart")
c.setAuthor("")
c.setTitle("Forward error and the rate of shared choices")
navy,teal,muted=map(HexColor,["#142F46","#007D72","#536678"])
def label(x,y,s,size=9,bold=False,color=navy):
    c.setFillColor(color)
    font="ChartBold" if bold else "Chart"
    size=min(size,size*144/pdfmetrics.stringWidth(s,font,size)) if x==296 else size
    c.setFont(font,size)
    c.drawString(x,y,s)
def line(x,y,z,w,col,width=.6):
    c.setLineWidth(width)
    c.setStrokeColor(col)
    c.line(x,y,z,w)
def point(e,r):
    return 28+460*e,30+96*r
label(27,139,"Minimum normalized log menu size",10,True)
for i in range(5):
    y=30+24*i
    label(3,y-3,("%.2f"%(i*.25)),8,color=muted)
    line(28,y,258,y,HexColor("#D6E1E7"))
for i in range(6):
    label(22+46*i,17,"%.1f"%(i*.1),8,color=muted)
label(98,3,"Normalized error budget",9)
p=c.beginPath()
p.moveTo(*point(.5,0))
for j in range(1,301):
    p.lineTo(*point(*curve(j*math.pi/300)))
c.setStrokeColor(teal)
c.setLineWidth(2)
c.drawPath(p)
x,y=point(*curve(math.pi/2))
c.setFillColor(navy)
c.circle(x,y,3,stroke=0,fill=1)
line(x+4,y+2,136,89,navy)
label(140,87,"(0.149, 0.318)",9,True)
line(278,18,278,137,HexColor("#BCD1D9"))
for y,s,b in [(124,"At the left endpoint",True),(110,"The leading cost is one unit",False),
             (99,"per anchor after scaling.",False),(78,"At the marked point",True),
             (64,"About 32% of that cost remains.",False),(43,"At the right endpoint",True),
             (29,"The leading cost vanishes.",False),(18,"Lower orders may still matter.",False)]:
    label(296,y,s,9,b,teal if b else navy)
c.showPage()
c.save()
