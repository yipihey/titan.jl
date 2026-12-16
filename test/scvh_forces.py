"""Verify shell forces and draw the first-face comparison."""
import math
from pathlib import Path
import sys

from check_mixed_lw import rows, save
from scvh_core import CORE, EPS, indexed, numeric


def summary(path):
    ref=indexed(CORE/"support/faces.csv","step","face")
    energy=indexed(path/"energy.csv","step","k")
    fixed=indexed(path/"faces.csv","step","face","model","case")
    for step in range(279,293):
        for face in range(1,13):
            key=str(step),str(face)
            r=numeric(ref[key])
            t=fixed[(*key,"archive","stored")]
            a=energy[key]
            b=energy[str(step),str(face+1)]
            assert float(t["stored"])==float(a["stored"])==r["du_dt"]
            assert r["p"]==float(a["p"]) and r["p_right"]==float(b["p"])
            # Reconstruct the full pressure force including turbulent pressure.
            area=4*math.pi*r["radius_cm"]**2
            force=area/r["dual_g"]
            scale=force*(r["p"]+r["p_right"])
            for column in ("linear","cubic"):
                delta=math.fsum((float(a[column]),-float(b[column]),r["pt"],-r["pt_right"]))
                accel=math.fsum((r["du_dt"],-r["pressure"],force*delta))
                final=float(a["a_"+column])
                assert abs(final-accel)<32*EPS*scale
                original=r["du_dt"]
                same_T=float(t[column])
                yield dict(step=step,face=face,method=column,stored=original,gravity=r["gravity"],
                           same_T=same_T,pressure_change=same_T-original,thermal_change=final-same_T,
                           same_u=final,delta_over_g=(final-original)/abs(r["gravity"]))


def figure(data):
    steps=list(range(279,293))
    curves={m:[r for r in data if r["face"]==1 and r["method"]==m] for m in ("linear","cubic")}
    for group in curves.values():
        assert [r["step"] for r in group]==steps
    x=lambda n:74+46*(n-279)
    y=lambda a:300-60*a
    yield '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 728 570" role="img" aria-labelledby="title desc">'
    yield '<title id="title">First interior face · acceleration in cm/s²</title>'
    yield '<desc id="desc">Both table interpolations accelerate outward at fixed temperature and inward at fixed gas energy. These are instantaneous force estimates.</desc>'
    yield '<rect width="728" height="570" fill="#fff"/>'
    yield '<g fill="#12283d" font-family="sans-serif" font-size="16">'
    yield '<text x="32" y="35" font-size="23" font-weight="bold">First interior face · acceleration (cm/s²)</text>'
    yield '<text x="32" y="64">Fixed density. Positive is outward. Only the gas pressure gradient changes.</text>'
    series=[("stored","Stored","#45596c",36),("same_T","SCVH at fixed T","#00765b",177),
            ("same_u","SCVH at fixed gas energy","#993848",410)]
    for key,label,color,pos in series:
        yield f'<path d="M{pos} 94h29" stroke="{color}" stroke-width="3"/>'
        yield f'<text x="{pos+38}" y="100" fill="{color}">{label}</text>'
    for tick in range(-3,3):
        color="#495a70" if tick==0 else "#dae2e8"
        yield f'<path d="M64 {y(tick)}H684" stroke="{color}"/>'
        yield f'<text x="51" y="{y(tick)+6}" text-anchor="end">{tick}</text>'
    for n in (279,282,285,288,292):
        yield f'<text x="{x(n)}" y="520" text-anchor="middle">{n}</text>'
    for key,_,color,_ in series:
        for method,group in curves.items():
            if key=="stored" and method=="cubic":
                continue
            pts=" ".join(f'{x(r["step"])},{y(r[key]):.2f}' for r in group)
            dash=' stroke-dasharray="7 5"' if method=="linear" and key!="stored" else ""
            yield f'<polyline fill="none" stroke="{color}" stroke-width="3" stroke-linejoin="round"{dash} points="{pts}"/>'
    yield '<text x="364" y="551" text-anchor="middle">Saved step · dashed lines use bilinear interpolation, solid table curves use cubic</text>'
    yield '</g></svg>'


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit("Expected DIRECTORY")
    folder=Path(sys.argv[1])
    data=list(summary(folder))
    assert len(data)==336
    save(folder/"decomposition.csv",data)
    with (folder/"acceleration.svg").open("x") as file:
        print(*figure(data),sep="\n",file=file)
