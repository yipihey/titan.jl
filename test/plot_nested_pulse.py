"""Show the temperature inversion and the energy exchange on a physical time axis."""
import csv
from math import ceil
from pathlib import Path
import sys


def draw(path):
    with path.open() as src:
        a=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(src) if int(r["step"])>=75]
    assert len(a)>10 and all(s["face"]==136 for s in a)
    def time(s):
        return (s["time_s"]-a[0]["time_s"])/31557600
    ink,gray,teal,rust,rule="#142d45","#415b74","#006e78","#b7491c","#d8e2ea"
    last=ceil(time(a[-1])/200)*200
    heat=max(abs(s[k]) for s in a for k in ("heat","outer_heat"))
    extent=ceil(heat*2)/2
    top=ceil(max(s[k] for s in a for k in ("inner_K","outer_K","centre_K"))/50)*50
    def x(t):
        return 91+510*t/last
    def y1(v):
        return 299-172*v/top
    def y2(v):
        return 452-78*v/extent
    def label(x,y,s,sz=15,col=ink,w=400,align="start"):
        print(f'<text x="{x}" y="{y}" fill="{col}" font-size="{sz}" font-weight="{w}" text-anchor="{align}">{s}</text>')
    def line(x,y,u,v,col=rule,width=1,dash="none"):
        print(f'<path d="M{x} {y}L{u} {v}" stroke="{col}" stroke-width="{width}" stroke-dasharray="{dash}"/>')
    def series(key,y,col):
        points=" ".join(f"{x(time(s)):.2f},{y(s[key]):.2f}" for s in a)
        print(f'<polyline points="{points}" fill="none" stroke="{col}" stroke-width="3" stroke-linejoin="round"/>')
    print('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 650 615" role="img" font-family="system-ui,sans-serif">')
    print('<title>Two adjacent shells on the 202-shell cloud grid</title><rect width="100%" height="100%" fill="white"/>')
    label(24,35,"Heat transfer across the face at 0.0172 pc",24,ink,650)
    for left,name,col in ((26,"Shell 136",teal),(186,"Shell 137",rust),(354,"Centre",gray)):
        line(left,68,left+25,68,col,3)
        label(left+33,73,name,16,col,600)
    label(24,105,"Gas temperature (K)",17,ink,650)
    label(24,348,"Convective heating (erg g⁻¹ s⁻¹)",17,ink,650)
    for t in range(0,last+1,200):
        for y,v in ((127,299),(374,530)):
            line(x(t),y,x(t),v)
        label(x(t),555,t,14,gray,align="middle")
    for v in range(0,top+1,50):
        line(91,y1(v),601,y1(v))
        label(78,y1(v)+5,v,14,gray,align="end")
    line(91,y1(54.5),601,y1(54.5),gray,1.5,"6 5")
    label(105,y1(54.5)-7,"CMB 54.5 K",14,gray)
    for v in (-extent,0,extent):
        line(91,y2(v),601,y2(v),rule if v else gray)
        label(78,y2(v)+5,f"{v:g}",14,gray,align="end")
    series("centre_K",y1,gray)
    for key,k,col in (("inner_K","heat",teal),("outer_K","outer_heat",rust)):
        series(key,y1,col)
        series(k,y2,col)
    label(345,589,"Years since step 75",16,ink,600,"middle")
    print("</svg>")


if __name__=="__main__":
    draw(Path(sys.argv[1]))
