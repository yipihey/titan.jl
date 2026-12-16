"""Draw the actual paired H₂ refresh histories, including the final unmixed checks."""
from collections import defaultdict
from math import ceil, floor, log10
from pathlib import Path
import sys

from cloud_line_work import depth_rows


def load(base):
    stages=defaultdict(list)
    for depth in (1,2):
        for r in depth_rows(base/f"d{depth}"):
            v=max(float(r[key]) for key in ("thermal","relative"))
            assert v>0
            stages[int(r["step"]),float(r["theta"]),depth].append(
                (int(r["newton"]),log10(v),int(r["thermal_zone"]),r["accepted"]=="true"))
    return stages


def svg(stages):
    steps=sorted({k for k,_,_ in stages})
    all_points=[p for stage in stages.values() for p in stage]
    xmax=10*ceil(max(p[0] for p in all_points)/10)
    ymin=floor(min(p[1] for p in all_points))
    ymax=ceil(max(p[1] for p in all_points))
    height=132+224*len(steps)
    yield f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 {height}" role="img" aria-labelledby="title desc">'
    yield '<title id="title">H₂ line convergence in coupled Run 66 replays</title>'
    yield '<desc id="desc">Maximum of thermal and relative line defects after each gas solve versus cumulative Newton iterations. Filled squares show the final unmodified transfer checks.</desc>'
    yield '<rect width="100%" height="100%" fill="#fff"/>'
    yield '<g font-family="Helvetica,Arial,sans-serif" font-size="13" fill="#183247">'
    yield '<text x="20" y="26" font-size="20" font-weight="bold">H₂ line closure after each gas solve</text>'
    colors={1:"#2563aa",2:"#c34a16"}
    for d,x in ((1,20),(2,193)):
        yield f'<path d="M{x} 48h27" stroke="{colors[d]}" stroke-width="3"/>'
        label="One direction" if d==1 else "Two directions"
        yield f'<text x="{x+34}" y="53">{label}</text>'
    yield '<path d="M373 48h28" stroke="#53685c" stroke-dasharray="4 3"/>'
    yield '<text x="409" y="53">Closure limit</text>'
    yield '<rect x="552" y="43" width="10" height="10"/>'
    yield '<text x="570" y="53">Accepted with fresh transfer</text>'
    for i,k in enumerate(steps):
        for j,t in enumerate((0.5,1.)):
            x0,y0=60+j*408,100+224*i
            X=lambda a:x0+327*a/xmax
            Y=lambda a:y0+156*(ymax-a)/(ymax-ymin)
            title="TR midpoint" if j==0 else "BDF endpoint"
            yield f'<text x="{x0}" y="{y0-14}" font-weight="bold">Step {k} · {title}</text>'
            for a in range(ymin,ymax+1):
                line='stroke="#53685c" stroke-dasharray="4 3"' if a==-6 else 'stroke="#dfe8ef"'
                yield f'<path d="M{x0} {Y(a):.2f}h327" {line}/>'
                yield f'<text x="{x0-8}" y="{Y(a)+4:.2f}" text-anchor="end">1e{a}</text>'
            for a in range(0,xmax+1,10):
                yield f'<text x="{X(a):.2f}" y="{y0+175}" text-anchor="middle">{a}</text>'
            for d in colors:
                points=stages[k,t,d]
                assert points[-1][-1] and not any(p[-1] for p in points[:-1])
                trace=" ".join(f"{X(x):.2f},{Y(y):.2f}" for x,y,_,_ in points)
                c=colors[d]
                yield f'<polyline fill="none" stroke="{c}" stroke-width="2.2" points="{trace}"/>'
                for n,(x,y,z,ok) in enumerate(points,1):
                    tag=f'Gas solve {n} · {x} Newton iterations · peak thermal error in shell {z}'
                    yield f'<g transform="translate({X(x):.2f} {Y(y):.2f})"><title>{tag}</title>'
                    if ok:
                        yield f'<rect x="-4" y="-4" width="8" height="8" fill="{c}"/>'
                    else:
                        yield f'<circle r="3" fill="#fff" stroke="{c}" stroke-width="1.7"/>'
                    yield '</g>'
    yield f'<text x="410" text-anchor="middle" y="{height-17}">Cumulative Newton iterations within each stage</text></g></svg>'


if __name__=="__main__":
    source,out=map(Path,sys.argv[1:])
    out.write_text("\n".join(svg(load(source)))+"\n")
