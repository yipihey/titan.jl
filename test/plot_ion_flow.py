"""Compare the first face at matching times. All accelerations are instantaneous."""
import csv
from pathlib import Path
import sys


def load(path):
    with path.open() as f:
        return {int(r["step"]):{k:float(v) for k,v in r.items()}
                for r in csv.DictReader(f) if r["N"]=="16"}


def figure(path):
    ordinary=load(path/"forces.csv")
    fixed=load(path/"fixed.csv")
    assert list(ordinary)==list(fixed)==list(range(293,304))
    assert all(a["original"]==fixed[n]["original"] for n,a in ordinary.items())
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 450" role="img">'
    yield '<title>Pressure substitutions at the first interior face of Run 69</title>'
    yield '<desc>Run 69 changes sign at step 301. Both pressure substitutions give inward acceleration at every sample.</desc>'
    yield '<rect width="800" height="450" fill="#fff"/>'
    yield '<g font-family="Helvetica, Arial, sans-serif" fill="#223951" font-size="15">'
    yield '<text x="42" y="36" font-size="22" font-weight="bold">How the central pressure gradient affects acceleration</text>'
    yield '<text x="42" y="64">First interior face · cm s⁻² · positive outward · recorded flow held fixed</text>'
    def x(n):
        return 78+68*(n-293)
    def y(a):
        assert -5<=a<=1
        return 174-38*a
    for v in range(-5,2):
        color="#8193a3" if not v else "#dfe6ec"
        yield f'<text x="62" y="{y(v)+5}" text-anchor="end">{v}</text>'
        yield f'<path d="M78 {y(v)}h680" stroke="{color}"/>'
    for j,label,key,source,color in (
            (51,"Run 69","original",ordinary,"#1e6793"),
            (206,"Same gas energy","substituted",fixed,"#ad4b18"),
            (475,"Transport and pressure work","substituted",ordinary,"#34735d")):
        dash=' stroke-dasharray="7 4"' if source is fixed else ""
        yield f'<path d="M{j} 99h36" stroke="{color}" stroke-width="3"{dash}/>'
        yield f'<text x="{j+45}" y="104">{label}</text>'
        coords=" ".join(f'{x(n)},{y(r[key]):.3f}' for n,r in source.items())
        yield f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="2.4"{dash}/>'
        for n,r in source.items():
            v=r[key]
            yield f'<circle cx="{x(n)}" cy="{y(v):.3f}" r="3.3" fill="{color}"><title>{label}, step {n}, {v:.5f} cm s⁻²</title></circle>'
    for n in ordinary:
        yield f'<text x="{x(n)}" y="389" text-anchor="middle">{n}</text>'
    yield '<text x="418" y="425" text-anchor="middle">Run 69 step · intervals vary in physical duration</text></g></svg>'


if __name__=="__main__":
    folder=Path(sys.argv[1])
    (folder/"acceleration.svg").write_text("\n".join(figure(folder))+"\n")
