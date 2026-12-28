"""Energy stored and transported through the seven-shell optical pulse window."""
from math import fsum, isfinite, pi
from pathlib import Path
import sys

from compare import file_digest, ledger, read, remaining, write
from compare_cloud_states import shell_volume
from vacuum import LSUN


def integrate(t,y):
    """Trapezoids and their local quadratic corrections on a nonuniform clock."""
    if len(t)!=len(y) or len(t)<3 or not all(map(isfinite,t+y)):
        raise ValueError("Incomplete samples")
    width = [b-a for a,b in zip(t,t[1:])]
    if min(width)<=0:
        raise ValueError("Expected ordered samples")
    slope = [(b-a)/h for a,b,h in zip(y,y[1:],width)]
    curvature = [(b-a)/(h+k) for a,b,h,k in zip(slope,slope[1:],width,width[1:])]
    # Integrating (t-t_i)(t-t_{i+1}) gives -h^3/6. Average the two
    # adjacent quadratic fits where both are available.
    corrections = [-h**3/6*(curvature[max(0,i-1)]+curvature[min(i,len(curvature)-1)])/2
                   for i,h in enumerate(width)]
    trapezoid = fsum((a+b)*h/2 for a,b,h in zip(y,y[1:],width))
    return trapezoid,fsum([trapezoid,*corrections])


def stored(s):
    # Shells 163 to 169 use zero-based indices 162 through 168.
    return fsum(shell_volume(s["r"][i],s["r"][i+1])*e for i in range(162,169)
                for e in (s["E_2"][i],s["radiation_lo"][6*i+1]))


def load_endpoint(path,row):
    if file_digest(path)!=row["sha256"]:
        raise ValueError("Unexpected checkpoint")
    _,clock,s = read(path,precise=True,include_h2=False)
    for j in (162,169):
        if float(row[f"L{j}"])!=4*pi*s["r"][j]**2*s["F_2"][j]/LSUN:
            raise ValueError("Unmatched face")
    return clock,s


def budgets(root,replays,curves,*,first=3629,target=(136594496840000.,0.)):
    paths = {}
    for r in ledger(curves):
        paths.setdefault(r["label"],[]).append(r)
    for label,rows in paths.items():
        if label not in ("reference","intermediate","trial","tight","fine"):
            raise ValueError("Unknown trajectory")
        start,a = load_endpoint(root/"ck"/f"ck_{first:09d}.h5",rows[0])
        end,b = load_endpoint(replays/label/f"step-{int(rows[-1]['step'])}.h5",rows[-1])
        t = [float(r["seconds"]) for r in rows]
        if (a["r"]!=b["r"] or t[0]!=0 or remaining(start,end)!=t[-1] or
                end!=target or
                [int(r["step"]) for r in rows]!=list(range(first,first+len(rows)))):
            raise ValueError("Wrong interval or grid")
        inner,outer = [integrate(t,[float(r[f"L{j}"])*LSUN for r in rows]) for j in (162,169)]
        change = stored(b)-stored(a)
        for method,inlet,exit_power in zip(("trapezoid","quadratic"),inner,outer,strict=True):
            remainder = fsum([change,exit_power,-inlet])
            yield dict(label=label,method=method,steps=len(t)-1,in_erg=inlet,out_erg=exit_power,
                       storage_erg=change,remainder_erg=remainder,fraction=remainder/inlet)


if __name__=="__main__":
    root,replays,curves,out = map(Path,sys.argv[1:])
    write(out,list(budgets(root,replays,curves)))
