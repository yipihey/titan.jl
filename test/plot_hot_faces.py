"""Plot actual TR-BDF2 endpoints. Each panel subtracts its own starting flux."""
from math import ceil, floor
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_spectrum import check


def figure(path):
    data = list(rows(path))
    start = int(min(r["step"] for r in data))-1
    check(start in (855,1042),"Unknown Run 98 experiment")
    settings = ("Runs use compensated density and radiation with the extra correction." if start==855
                else "Runs use compensated radiation exchange on the original density grid.")
    levels = (1,2,4,8,16)
    colors = ("#77727f","#9d5300","#7454ad","#007c86","#134986")
    curves = {}
    for face in (32,33):
        for n in levels:
            series = [r for r in data if r["face"]==face and r["parts"]==n]
            check(len(series)==n and all(r["step"]==start+i for i,r in enumerate(series,1)),
                  "Incomplete Run 98 history")
            curves[face,n] = [(0.,0.)]+[(r["elapsed_s"],r["delta_from_start"]/1000) for r in series]
    end, = {c[-1][0] for c in curves.values()}
    values = [y for c in curves.values() for _,y in c]
    tick = 50 if max(values)-min(values)<=450 else 100
    lo,hi = tick*floor(min(values)/tick),tick*ceil(max(values)/tick)
    check(lo<0<hi,"Check axis range")
    def line(a,b,c,d,color,width=1):
        return f'<path d="M{a:.2f} {b:.2f}L{c:.2f} {d:.2f}" stroke="{color}" stroke-width="{width}"/>'
    def label(x,y,text,size=14,anchor="start",weight=400):
        return f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" font-weight="{weight}">{text}</text>'
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1040" height="520" viewBox="0 0 1040 520" role="img">',
           f'<title>Run 98 IR flux changes on two faces over the same {end:.3f} seconds</title>',
           '<rect width="1040" height="520" fill="#fff"/>',
           '<g font-family="system-ui, sans-serif" fill="#182e48">',
           label(30,36,f"Run 98   /   IR flux change since checkpoint {start}",23,weight=650),
           label(30,63,"Comoving flux minus its initial value (10³ erg cm⁻² s⁻¹)   ·   positive means an increase",15)]
    for j,(n,color) in enumerate(zip(levels,colors)):
        x = 30+j*144
        svg.extend([line(x,94,x+27,94,color,3),label(x+38,99,f"{n} step"+("s" if n>1 else ""))])
    for j,face in enumerate((32,33)):
        left = 79+507*j
        right = left+411
        X = lambda t:left+411*t/end
        Y = lambda v:414-250*(v-lo)/(hi-lo)
        row = next(r for r in data if r["face"]==face)
        svg.append(label(left,141,f'Face {face}     r = {row["r_cm"]/1e12:.3f} × 10¹² cm',17,weight=600))
        for t in (*range(0, int(end), 100 if end<500 else 200),end):
            svg.extend([line(X(t),164,X(t),414,"#e2e9ee"),
                        label(X(t),437,f"{t:.1f}" if t==end else str(t),13,"middle")])
        for v in range(lo,hi+1,tick):
            svg.extend([line(left,Y(v),right,Y(v),"#dce3eb"),label(left-10,Y(v)+5,str(v),13,"end")])
        svg.append(line(left,Y(0),right,Y(0),"#758296",1.5))
        for n,color in zip(levels,colors):
            xy = [(X(t),Y(y)) for t,y in curves[face,n]]
            points = " ".join(f"{x:.2f},{y:.2f}" for x,y in xy)
            svg.append(f'<polyline points="{points}" stroke="{color}" stroke-width="2" fill="none"/>')
            for x,y in xy[1:]:
                svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.5" fill="{color}" stroke="white"/>')
    svg += [label(520,467,"Elapsed time (s)",15,"middle",550),
            label(30,499,"Points are accepted endpoints. Lines only connect samples. "+settings,13),
            "</g></svg>"]
    return "\n".join(svg)


if __name__=="__main__":
    print(figure(Path(sys.argv[1])))
