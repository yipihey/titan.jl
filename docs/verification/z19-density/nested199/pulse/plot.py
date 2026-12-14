"""Plot accepted centre samples and finite-volume density changes. No smoothing."""
import csv
from html import escape
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[4]/"scripts"))
from abn02_density import PC_CM
from cloud_acoustics import fixed_steps, log_rate
from cloud_prefix import pinned_provenance

KYR = 31557600e3
BLUE = "#136595"
RED = "#b34120"


def centre(path, first, last):
    with path.open() as f:
        values = {int(float(r["step"])):(float(r["t_yr"])/1000,float(r["T_c"]))
                  for r in csv.DictReader(f)}
    return [values[i] for i in range(first,last+1)]


def graph(fine,base):
    pinned_provenance(fine,HERE/"pin/prefix.sha256",range(41,55))
    points = centre(HERE/"pin/diagnostics.csv",41,54)
    samples = centre(base/"diagnostics.csv",40,41)
    cells = []
    for i,begin,end,dt,a,b,f in fixed_steps(fine,42,54):
        if points[i-41][1]!=b["T"][0] or b["r"][0]!=0:
            raise ValueError("Unexpected grid or central temperature")
        for k,(rho0,rho1) in enumerate(zip(a["rho"],b["rho"],strict=True)):
            r,R = b["r"][k]/PC_CM,b["r"][k+1]/PC_CM
            if r<0.1 and R>0.0001:
                cells.append((begin/KYR,end/KYR,max(r,0.0001),min(R,0.1),
                              KYR*log_rate(dt,rho0,rho1)))
    peak = max(abs(v) for *_,v in cells)
    def x(t):
        return 92+790*(t-points[0][0])/(points[-1][0]-points[0][0])
    def y(T):
        return 263-8.5*(T-140)
    def z(r):
        return 571-75*(math.log10(r)+4)
    def label(x,y,text,size=14,color="#35495c",anchor="start",weight=400):
        print(f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" fill="{color}" '
              f'text-anchor="{anchor}" font-weight="{weight}">{escape(str(text))}</text>')
    def line(x,y,X,Y,color="#d6dee5",width=1):
        print(f'<path d="M{x:.2f} {y:.2f} L{X:.2f} {Y:.2f}" stroke="{color}" stroke-width="{width}"/>')
    def color(v):
        t = abs(v)/peak
        rgb = (12,105,129) if v>0 else (179,65,32)
        return "#"+"".join(f"{round(248*(1-t)+c*t):02x}" for c in rgb)
    print('<svg xmlns="http://www.w3.org/2000/svg" width="930" height="697" viewBox="0 0 930 697" font-family="Helvetica,Arial,sans-serif">')
    print('<rect width="930" height="697" fill="white"/>')
    label(40,34,"The central temperature rebound in Run 58",23,weight=700)
    label(40,60,"ABN02    /    z = 19 initial profile    /    199 fixed spherical shells",15)
    label(92,88,"Central gas temperature (K)",15,weight=700)
    for tick in (140,145,150,155,160):
        line(92,y(tick),882,y(tick))
        label(80,y(tick)+5,tick,anchor="end")
    for tick in range(380,480,10):
        line(x(tick),93,x(tick),263,"#e5ebee")
        label(x(tick),596,tick,anchor="middle")
    for a,b in zip(points,points[1:]):
        line(x(a[0]),y(a[1]),x(b[0]),y(b[1]),BLUE,2)
    for t,T in points:
        print(f'<circle cx="{x(t):.2f}" cy="{y(T):.2f}" r="4" fill="{BLUE}"/>')
    for t,T in samples:
        print(f'<rect x="{x(t)-4:.2f}" y="{y(T)-4:.2f}" width="8" height="8" fill="{RED}"/>')
    label(92,286,"●   Run 58, 199 shells",14,BLUE,weight=700)
    label(302,286,"■   Run 57, 100 shells",14,RED,weight=700)
    label(882,286,"Symbols show accepted times",anchor="end")
    label(92,329,"Run 58   /   Logarithmic density change per kyr",15,weight=700)
    print('<g shape-rendering="crispEdges">')
    for a,b,r,R,v in cells:
        print(f'<rect x="{x(a):.3f}" y="{z(R):.3f}" width="{x(b)-x(a):.3f}" '
              f'height="{z(r)-z(R):.3f}" fill="{color(v)}"/>')
    print('</g>')
    for k in (-1,-2,-3,-4):
        label(80,z(10**k)+5,f"{10**k:g}",anchor="end")
    print('<text transform="translate(17 458) rotate(-90)" text-anchor="middle" fill="#35495c" font-size="14">Radius (pc)</text>')
    label(487,620,"Time since initialization (kyr)",15,anchor="middle",weight=700)
    for i in range(200):
        print(f'<rect x="{347+1.4*i:.2f}" y="636" width="1.5" height="12" fill="{color(peak*(2*i/199-1))}"/>')
    label(340,648,f"Density falls   −{peak:.4f}",anchor="end")
    label(636,648,f"+{peak:.4f}   Density rises")
    label(487,679,"Each rectangle spans one accepted interval and its shell. The plot shows a radial subset.",14,anchor="middle")
    print("</svg>")


if __name__=="__main__":
    graph(*map(Path,sys.argv[1:]))
