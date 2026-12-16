"""Render the two local first-face force experiments from verified CSV rows."""
import csv
from pathlib import Path
import sys


def lines(path):
    with path.open() as stream:
        return {(r["case"],int(r["step"])):r for r in csv.DictReader(stream) if r["face"]=="1"}


def figure(folder,*,dissolution=False):
    trace=lines(folder/"forces.csv")
    if dissolution:
        common=trace
        label1,label2="With dissolution","Without dissolution"
        field2="previous"
        description="The added ion pressure and composition response give outward acceleration late in the test. Without dissolution the acceleration stays inward."
    else:
        common=lines(folder/"common.csv")
        label1,label2="Trace screening","Shared free energy"
        field2="response"
        description="Archived acceleration is outward. Both shared free energy tests are inward at every sample."
    steps=range(279,293)
    cases=("bound_min","bound_max")
    x=lambda n: 78+42*(n-279)
    y=lambda a: 264-144*a if dissolution else 300-180*a
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 694 560" role="img" aria-labelledby="title desc">'
    yield '<title id="title">Acceleration at the first interior face</title>'
    yield f'<desc id="desc">{description} Dashed curves use the larger bound partition sum.</desc>'
    yield '<rect width="694" height="560" fill="#fff"/>'
    yield '<g fill="#142738" font-family="sans-serif" font-size="16">'
    yield '<text x="30" y="33" font-size="22" font-weight="bold">First interior face · acceleration (cm/s²)</text>'
    yield '<text x="30" y="60">Only the thermal pressure gradient changes in each test.</text>'
    for v in ((1,.5,0,-.5,-1,-1.5) if dissolution else (1,.5,0,-.5,-1)):
        color="#68808d" if v==0 else "#dce4e7"
        yield f'<path d="M78 {y(v)}h546" stroke="{color}"/>'
        yield f'<text x="61" y="{y(v)+6}" text-anchor="end">{v:g}</text>'
    for n in (279,282,285,288,292):
        yield f'<text x="{x(n)}" y="506" text-anchor="middle">{n}</text>'
    yield '<text x="351" y="536" text-anchor="middle">Saved step · positive is outward</text>'
    for i,(rows,field,color,label,anchor) in enumerate((
        (trace,"original","#374a5a","Archived",30),
        (trace,"response","#af5404",label1,178),
        (common,field2,"#006697",label2,395))):
        yield f'<path d="M{anchor} 87h28" stroke="{color}" stroke-width="3"/>'
        yield f'<text x="{anchor+36}" y="93" fill="{color}">{label}</text>'
        for case in cases[:1] if not i else cases:
            points=" ".join(f"{x(n)},{y(float(rows[case,n][field])):.2f}" for n in steps)
            dash=' stroke-dasharray="8 5"' if case=="bound_max" else ""
            yield f'<polyline fill="none" stroke="{color}" stroke-linejoin="round" stroke-width="3"{dash} points="{points}"/>'
    yield '</g></svg>'


if __name__=="__main__":
    if len(sys.argv)!=2 and sys.argv[2:]!=["dissolution"]:
        raise SystemExit("Expected FOLDER [dissolution]")
    folder=Path(sys.argv[1])
    with (folder/"acceleration.svg").open("x") as stream:
        print(*figure(folder,dissolution=len(sys.argv)==3),sep="\n",file=stream)
