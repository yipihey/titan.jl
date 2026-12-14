"""Plot accepted central states from the common-clock and follow-up tables."""
import csv
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
INK, BLUE, RED = "#203449", "#11648d", "#b43f1f"


def data(name):
    with (HERE/name).open() as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def label(x,y,text,size=15,anchor="start",color=INK,bold=False):
    print(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" '
          f'fill="{color}" font-weight="{700 if bold else 400}">{escape(str(text))}</text>')


def panel(left,top,width,height,xticks,yticks,title,*,xvalue=lambda row:row["time_s"]/31557600e3):
    def x(v):
        return left+width*(v-xticks[0])/(xticks[-1]-xticks[0])
    def y(v):
        return top+height*(yticks[-1]-v)/(yticks[-1]-yticks[0])
    label(left,top-15,title,16,bold=True)
    for tick in xticks:
        print(f'<path d="M{x(tick)} {top} v{height}" stroke="#e7ebee"/>')
        label(x(tick),top+height+22,tick,14,"middle")
    for tick in yticks:
        print(f'<path d="M{left} {y(tick)} h{width}" stroke="#d6dfe7"/>')
        label(left-10,y(tick)+5,tick,14,"end")

    def plot(rows,key,color,factor=1):
        points = [(x(xvalue(r)),y(r[key]*factor)) for r in rows]
        if any(not (left<=a<=left+width and top<=b<=top+height) for a,b in points):
            raise ValueError("Sample outside axes")
        pairs = " ".join(f"{a:.2f},{b:.2f}" for a,b in points)
        print(f'<polyline points="{pairs}" fill="none" stroke="{color}" stroke-width="2.2"/>')
        for a,b in points:
            print(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="3.6" fill="{color}" stroke="white"/>')
    return plot


if __name__=="__main__":
    paired = data("follow.csv")
    fine = [r for r in data("fine-flow.csv") if r["step"]>=53]
    if (paired[-1]["time_s"],paired[-1]["fine_centre_K"])!=(fine[0]["time_s"],fine[0]["T1_K"]):
        raise ValueError("Expected a shared endpoint")
    print('<svg xmlns="http://www.w3.org/2000/svg" width="920" height="635" '
          'viewBox="0 0 920 635" font-family="Helvetica,Arial,sans-serif">')
    print('<rect width="920" height="635" fill="white"/>')
    label(34,36,"An early compression pulse in the z = 19 replay",25,bold=True)
    label(34,63,"Same output times through 290.886 kyr",16)
    label(638,63,"100 shells",16,color=BLUE,bold=True)
    label(760,63,"199 shells",16,color=RED,bold=True)
    top = panel(82,112,790,172,[100,125,150,175,200,225,250,275,300],[140,150,160,170,180],
                "Central temperature (K)")
    top(paired,"base_centre_K",BLUE)
    top(paired,"fine_centre_K",RED)
    elapsed = (fine[-1]["time_s"]-fine[0]["time_s"])/31557600
    label(34,352,f"The next {elapsed:,.0f} years on the finer grid",19,bold=True)
    ticks = [290,291,292,293,294,295]
    panel(82,407,340,135,ticks,[130,160,190,220,250],"Central temperature (K)")(fine,"T1_K",RED)
    panel(528,407,344,135,ticks,[2,3,4,5,6,7],"Central density (10⁻²¹ g cm⁻³)")(fine,"rho1",RED,1e21)
    label(460,599,"Time from initialization (kyr) on all axes",16,"middle")
    label(460,622,"Dots mark accepted states. Lines connect samples. Both replays start at step 34.",14,"middle")
    print("</svg>")
