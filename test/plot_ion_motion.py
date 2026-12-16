"""Plot the isolated two-shell experiment, optionally with a coupled replay."""
import csv
from pathlib import Path
import sys


def samples(path):
    with path.open() as f:
        data = [r for r in csv.DictReader(f) if r["N"]=="1024"
                and ((r["step"],r["i"])==("291","1024") or r["step"]=="292")]
    assert len(data)==1025
    dt = float(data[-1]["dt"])
    return [(j*dt,float(r["u"])/100) for j,r in enumerate(data)]


def draw(folder,cloud=None):
    paths = {m:samples(folder/("shell-"+m)/"motion.csv") for m in ("hermite","linear","spline")}
    width = paths["hermite"][-1][0]
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 840 655" role="img">'
    yield '<title>Shared face velocity in two reacting mass shells during the last imposed interval</title>'
    yield '<rect width="840" height="655" fill="white"/>'
    yield '<g font-family="Helvetica, sans-serif" font-size="15" fill="#263c54">'
    title = "The shared face changes direction between snapshots"
    subtitle = "Two-shell experiment · 1,024 substeps from 291 to 292 · positive velocity is outward"
    panels = [(241,12,("hermite","spline"),"Two smooth outer trajectories"),
              (483,80,("linear","hermite"),"Effect of abrupt changes in outer velocity")]
    colors = dict(hermite="#12669a",spline="#b54423",linear="#765199")
    labels = [(78,"hermite","Match boundary velocities"),(340,"spline","Continuous acceleration"),(590,"linear","Linear in radius")]
    if cloud:
        with cloud.open() as f:
            records=list(csv.DictReader(f))
        for n in (8,16,32):
            paths[n]=[(float(r["elapsed"]),float(r["velocity"])/100) for r in records if int(r["parts"])==n]
            assert len(paths[n])==n+1 and paths[n][-1][0]==width
        title = "One reversal in the cloud and three in the driven shells"
        subtitle = "Same enclosed gas mass · different ion and pressure histories · positive velocity is outward"
        colors.update({8:"#765199",16:"#5095b3",32:"#016451"})
        labels = [(80,32,"Cloud, 32 steps"),(322,"hermite","Two shells, Hermite"),(574,"spline","Two shells, spline")]
        panels = [(241,12,("hermite","spline",32),"Different trajectories over the same time interval"),
                  (483,10,(32,16,8),"Cloud · 8 steps (large rings), 16 (small rings) and 32 (line)")]
    yield f'<text x="28" y="36" font-weight="bold" font-size="23">{title}</text>'
    yield f'<text x="28" y="62">{subtitle}</text>'
    for left,key,label in labels:
        dash = 'stroke-dasharray="6 4"' if key=="spline" else ""
        yield f'<path d="M{left} 91h28" stroke="{colors[key]}" stroke-width="3" {dash}/>'
        yield f'<text x="{left+35}" y="96" fill="{colors[key]}">{label}</text>'
    def x(t):
        return 80+720*t/width
    for center,span,keys,title in panels:
        yield f'<text x="80" y="{center-104}" font-weight="bold">{title} · m/s</text>'
        def y(v):
            return center-90*v/span
        for v in (-span,-span//2,0,span//2,span):
            shade = "#8394a6" if v==0 else "#e0e7ec"
            yield f'<text x="65" y="{y(v)+5}" text-anchor="end">{v}</text>'
            yield f'<path d="M80 {y(v)}h720" stroke="{shade}"/>'
        for key in keys:
            assert all(abs(v)<=span for _,v in paths[key])
            if key in (8,16):
                for t,v in paths[key]:
                    radius = 5 if key==8 else 3
                    yield f'<circle cx="{x(t):.2f}" cy="{y(v):.2f}" r="{radius}" fill="none" stroke="{colors[key]}" stroke-width="1.5"/>'
                continue
            coords = " ".join(f"{x(t):.2f},{y(v):.2f}" for t,v in paths[key])
            dash = 'stroke-dasharray="6 4"' if key=="spline" else ""
            yield f'<polyline points="{coords}" fill="none" stroke="{colors[key]}" stroke-width="2.5" {dash}/>'
        for t in (0,500,1000,1500,2000,width):
            yield f'<text x="{x(t)}" y="{center+111}" text-anchor="middle">{t:.0f}</text>'
    yield '<text x="440" y="628" text-anchor="middle">Time since step 291 (s)</text></g></svg>'


if __name__=="__main__":
    folder,out,*cloud = map(Path,sys.argv[1:])
    out.write_text("\n".join(draw(folder,*cloud))+"\n")
