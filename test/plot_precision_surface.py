"""Plot angular intensity and enclosed excess using the same annuli."""
from math import log10
from pathlib import Path
import sys

from cloud_ledger_balance import rows

AU = 1.495978707e13


def plot(path):
    data = [r for r in rows(path) if r["theta"]==1]
    assert len(data)==101 and all(r["flux"]>0 for r in data)
    band, = [r for r in rows(path.with_name("bands99.csv")) if r["theta"]==1 and r["group"]==1]
    step=int(band["step"])
    end = data[-1]["cumulative"]
    half=next(r for r in data if r["cumulative"]>=end/2)
    lo,hi=map(round,(half["inner_cm"]/AU,half["outer_cm"]/AU))
    ink, blue, rust = "#172f49", "#006e78", "#ae4518"

    def x(au):
        return 70 + (1 + log10(au))*78

    def y(pct):
        return 336 - 2.18*pct

    def label(a,b,s,size=15,color=ink,anchor="start",weight=400):
        print(f'<text x="{a}" y="{b}" text-anchor="{anchor}" font-size="{size}" fill="{color}" font-weight="{weight}">{s}</text>')

    def line(a,b,c,d,color="#dbe4ee",width=1):
        print(f'<path d="M{a:.2f} {b:.2f} L{c:.2f} {d:.2f}" stroke="{color}" stroke-width="{width}"/>')

    print('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 750 435" role="img" font-family="system-ui,sans-serif">')
    print(f'<title>Run 99 at step {step}. Half the excess falls inside {lo} to {hi} AU in projection.</title>')
    print('<rect width="100%" height="100%" rx="12" fill="white"/>')
    label(27,33,"Where the escaping infrared light appears",23,weight=650)
    label(27,58,f"Run 99   ·   Step {step}   ·   Group 1   ·   Fixed cloud frame",15)
    for p in (0,25,50,75,100):
        line(70,y(p),702,y(p))
        label(60,y(p)+5,f"{p}%",14,anchor="end")
    for i,txt in enumerate(("0.1","1","10","100","1k","10k","100k","1M","10M")):
        a=x(10**(i-1))
        line(a,y(0),a,y(100))
        label(a,358,txt,14,anchor="middle")
    line(60,87,90,87,blue,3)
    label(99,92,"Outgoing intensity above CMB (% of CMB)",14,blue,weight=600)
    print(f'<circle cx="404" cy="87" r="4" fill="{rust}"/>')
    label(416,92,"Enclosed share of net IR flux",14,rust,weight=600)
    for r in data:
        b=r["outer_cm"]/AU
        if b < .1:
            continue
        a=max(.1,r["inner_cm"]/AU)
        level=y(100*r["excess"])
        line(x(a),level,x(b),level,blue,3)
        share=100*r["cumulative"]/end
        print(f'<circle cx="{x(b):.2f}" cy="{y(share):.2f}" r="3.4" fill="{rust}"><title>Inside {b:.4g} AU · {share:.5g}%</title></circle>')
    label(453,224,"Half of the excess",15,rust,weight=650)
    label(453,245,f"inside {lo}–{hi} AU",15,rust)
    line(x((lo+hi)/2)+7,y(50),445,227,rust,1.3)
    label(385,387,"Projected radius in AU (log scale)",16,anchor="middle",weight=600)
    label(385,415,"Bars show individual annuli. Dots include all smaller radii down to zero.",14,anchor="middle")
    print("</svg>")


if __name__=="__main__":
    plot(Path(sys.argv[1]))
