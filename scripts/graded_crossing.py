"""Compare sonic crossings at identical radii and H₂ depletion in identical volumes."""
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import csv
import sys

from graded_ledger import read


def samples(folder,work,n):
    """n fine shells per coarse shell. Time starts at the first available sample."""
    groups = groupby(read(folder/"zones.csv"),key=lambda r:r["step"])
    times = []
    previous = None
    for (step,g),w in zip(groups,read(work),strict=True):
        z = list(g)
        if (step!=w["step"] or not step.is_integer() or not 0<w["dt_s"]<float("inf")
                or [r["k"] for r in z]!=list(range(1,len(z)+1)) or len(z)<17*n):
            raise ValueError("Invalid profile or clock")
        if previous is not None:
            if step!=previous+1:
                raise ValueError("Missing step")
            times.append(w["dt_s"])
        previous = step
        for j in (15,16):
            k = j*n
            a,b = z[k-1:k+1]
            mass = [z[i]["m"]-z[i-1]["m"] for i in range(k,k+n)]
            fields = [z[i]["xH2"] for i in range(k,k+n)]
            if (not all(0<m<float("inf") for m in mass) or not all(0<=x<=1 for x in fields)
                    or not all(0<c<float("inf") for c in (a["cs"],b["cs"]))):
                raise ValueError("Invalid gas state")
            yield dict(step=int(step),elapsed=fsum(times),face=j,r=a["r"],outer=z[k+n-1]["r"],
                       sonic=-a["u"]-min(a["cs"],b["cs"]),
                       x=fsum(m*x for m,x in zip(mass,fields))/fsum(mass))


def crossing(series,key,level):
    """Require a unique downward crossing. Retain the sampling bracket."""
    if not series or any(not isfinite(r[key]) for r in series):
        raise ValueError("Invalid crossing data")
    if series[0][key]<=level or series[-1][key]>level:
        raise ValueError("Incomplete crossing")
    (a,b), = ((a,b) for a,b in zip(series,series[1:]) if a[key]>level>=b[key])
    dt = b["elapsed"]-a["elapsed"]
    if dt<=0 or b["step"]!=a["step"]+1:
        raise ValueError("Invalid bracket")
    return a,b,a["elapsed"]+dt*(a[key]-level)/(a[key]-b[key])


def compare(coarse,fine,labels=("coarse","fine"),*,first_face=15,levels=(.3,.2,.1)):
    faces = first_face,first_face+1
    for face in faces:
        radii = {(r["r"],r["outer"]) for grid in (coarse,fine) for r in grid if r["face"]==face}
        if len(radii)!=1 or not all(0<r<R<float("inf") for r,R in radii):
            raise ValueError("Expected common fixed radii")
    for key,level in [("sonic",0.)]+[("x",x) for x in levels]:
        for grid,rows in zip(labels,(coarse,fine),strict=True):
            (a,b,t),(c,d,u) = [crossing([r for r in rows if r["face"]==j],key,level)
                                for j in faces]
            yield dict(grid=grid,field=key,level=level,first=b["step"],last=d["step"],
                       lower=c["elapsed"]-b["elapsed"],seconds=u-t,upper=d["elapsed"]-a["elapsed"])


def write(path,rows):
    with path.open("x") as f:
        writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    base,*folders = map(Path,sys.argv[1:])
    grids = [list(samples(folder,base/name/"work.csv",n))
             for n,(folder,name) in enumerate(zip(folders,("coarse","fine"),strict=True),1)]
    result = list(compare(*grids))
    for name,rows in zip(("coarse","fine"),grids):
        write(base/name/"samples.csv",rows)
    write(base/"crossings.csv",result)
