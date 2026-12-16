"""First-shell motion across seven time refinements at fixed enclosed mass."""
from pathlib import Path
import csv
import sys


def load(file):
    with file.open() as stream:
        return [{k:float(v) for k,v in row.items() if v} for row in csv.DictReader(stream)]


def figure(root):
    start=load(root/"start.csv")[0]
    data=load(root/"history.csv")
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 490" width="800" height="490">'
    yield '<rect width="800" height="490" fill="#fff"/>'
    yield '<g fill="#183650" font-size="15" font-family="Helvetica,Arial,sans-serif">'
    yield '<text x="36" y="36" font-size="22" font-weight="bold">Motion of the first shell boundary</text>'
    yield f'<text x="36" y="62">Enclosed gas mass {start["mass"]/1e27:.4f} × 10²⁷ g · velocity in m/s · positive outward</text>'
    def x(t):
        return 78+680*t/14000
    def y(u):
        return 282-u*.027
    for i in range(-4,7,2):
        yy=y(1000*i)
        color="#72859a" if i==0 else "#dce3ea"
        yield f'<path d="M78 {yy}h680" stroke="{color}"/>'
        yield f'<text x="64" y="{yy+5}" text-anchor="end">{10*i}</text>'
    for i in range(0,15,2):
        yield f'<text x="{x(i*1000)}" y="439" text-anchor="middle">{i:,}</text>'
    yield '<text x="418" y="467" text-anchor="middle">Thousands of seconds since Run 69 checkpoint 292</text>'
    for level,label,color,dash,pos in (
            (1,"1 part","#9471a8","3 5",50),(4,"4 parts","#bf5c27","7 4",176),
            (64,"64 parts","#006e65","none",306),(0,"Run 69 at matched mass","#235da0","none",453)):
        series=[r for r in data if r["N"]==(level or 64)]
        key="u" if level else "ref_u"
        pts=[(x(0),y(start["u"]))]+[(x(r["elapsed"]),y(r[key])) for r in series if key in r]
        yield f'<text x="{pos+47}" y="96">{label}</text>'
        if level:
            coords=" ".join(f"{a:.2f},{b:.2f}" for a,b in pts)
            yield f'<g fill="none" stroke="{color}" stroke-width="2.7" stroke-dasharray="{dash}">'
            yield f'<path d="M{pos} 91h38"/><polyline points="{coords}"/></g>'
        else:
            for a,b in pts+[(pos+20,91)]:
                yield f'<circle cx="{a:.2f}" cy="{b:.2f}" r="4.2" fill="{color}"/>'
    yield '</g></svg>'


if __name__=="__main__":
    root=Path(sys.argv[1])
    (root/"velocity.svg").write_text("\n".join(figure(root))+"\n")
