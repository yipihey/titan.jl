"""Track divergence and spherical shear maxima independently of sonic and H₂ markers."""
import csv
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from compare_cloud_forces import R_SUN
from graded_crossing import write
from graded_ledger import read
from graded_surface import candidate


def rates(r,u):
    """Spherical shell averages in cgs. Positive values indicate compression."""
    if len(r)!=len(u) or r[0]!=0 or u[0]!=0 or not all(map(isfinite,(*r,*u))):
        raise ValueError("Invalid regular centre")
    div,shear = [],[]
    for i,(a,b,v,w) in enumerate(zip(r,r[1:],u,u[1:])):
        if b<=a:
            raise ValueError("Unordered radii")
        c = 3*(a*a*v-b*b*w)/((b-a)*(b*b+a*b+a*a))
        div.append(c)
        # Remove homologous contraction, using the residual's centre limit.
        shear.append(max(0.,(v-w)/(b-a)+0.5*(v/a+w/b)) if i and c>0 else 0.)
    return div,shear


def peak(r,y):
    i = max(range(len(y)),key=y.__getitem__)
    if y[i]<=0:
        raise ValueError("Missing compression")
    lo = hi = i
    while lo>0 and y[lo-1]>=0.5*y[i]:
        lo -= 1
    while hi+1<len(y) and y[hi+1]>=0.5*y[i]:
        hi += 1
    return dict(shell=i+1,peak=y[i],left=r[i]/R_SUN,right=r[i+1]/R_SUN,
                width=(r[hi+1]-r[lo])/R_SUN,cells=hi-lo+1,origin=int(lo==0))


def central(folder,events):
    """Characterize the same initial central criterion used in the phone replay."""
    zones = read(folder/"zones.csv")
    n = int(max(z["k"] for z in zones))
    rows = [e for e in events if e["nz"]==n]
    mark = next(e for e in rows if e["central"]==1)
    z = [a for a in zones if a["step"]==mark["step"]]
    if ([a["k"] for a in z]!=list(range(1,n+1)) or z[0]["xH2"]!=mark["xH2"]
            or z[0]["rho"]!=mark["rho"] or candidate(z)["sonic"]!=mark["sonic"]):
        raise ValueError("Different central transition")
    r = [0.]+[a["r"]*R_SUN for a in z]
    fields = rates(r,[0.]+[a["u"] for a in z])
    for field,y in zip(("compression","shear"),fields):
        yield dict(nz=n,step=int(mark["step"]),field=field,**peak(r,y))


def profiles(base,folder,name,n):
    with (base/name/"track.csv").open() as f:
        track = list(csv.DictReader(f))
    groups = groupby(read(folder/"zones.csv"),lambda z:z["step"])
    times = []
    grid = None
    for w,(step,group) in zip(track,groups,strict=True):
        z = list(group)
        r = [0.]+[a["r"]*R_SUN for a in z]
        u = [0.]+[a["u"] for a in z]
        sonic = candidate(z)["sonic"]-1
        jump = max(range(1,len(z)),key=lambda j:z[j]["xH2"]-z[j-1]["xH2"])
        if (step!=int(w["step"]) or sonic!=int(w["sonic_face"]) or jump!=int(w["jump_face"])
                or (grid is not None and grid!=r) or len(z)!=101+(n-1)*36):
            raise ValueError("Different grid or marker")
        if grid is not None:
            times.append(float(w["dt"]))
        grid = r
        # Each of the first 36 parents is split into n shells.
        views = [(name,1)]
        if n>1:
            views.append((name+"_common",n))
        for label,stride in views:
            indices = list(range(0,36*n,stride))+list(range(36*n,len(r)))
            radii = [r[j] for j in indices]
            fields = rates(radii,[u[j] for j in indices])
            for field,y in zip(("compression","shear"),fields):
                row = dict(grid=label,step=int(step),elapsed=fsum(times),field=field,
                           sonic=r[sonic]/R_SUN,molecular=r[jump]/R_SUN,**peak(radii,y))
                yield row,radii,y


def crossings(records):
    # At a fixed interface the maximum moves outward when the shell on
    # the outside overtakes its inner neighbor. Avoid subsidiary peaks.
    for grid in ("coarse","fine","fine_common"):
        for field in ("compression","shear"):
            group = [(row,r,y) for row,r,y in records if row["grid"]==grid and row["field"]==field]
            for (a,r,x),(b,s,y) in zip(group,group[1:]):
                if r!=s or b["step"]!=a["step"]+1 or b["elapsed"]<=a["elapsed"]:
                    raise ValueError("Inconsistent history")
                j = a["shell"]
                if b["shell"]==j:
                    continue
                if abs(b["shell"]-j)!=1:
                    raise ValueError("Peak skipped a shell")
                j = min(j,b["shell"])
                left = x[j]-x[j-1]
                right = y[j]-y[j-1]
                w = -left/(right-left)
                if not 0<=w<=1:
                    raise ValueError("Unbracketed peak transition")
                profile = [p+w*(q-p) for p,q in zip(x,y,strict=True)]
                measure = peak(r,profile)
                yield dict(grid=grid,field=field,face=j,radius=r[j]/R_SUN,
                           direction=b["shell"]-a["shell"],step=b["step"],
                           lower=a["elapsed"],upper=b["elapsed"],
                           elapsed=a["elapsed"]+w*(b["elapsed"]-a["elapsed"]),
                           peak=measure["peak"],width=measure["width"],cells=measure["cells"])


def passage(events):
    for grid,n in (("coarse",1),("fine",2),("fine_common",1)):
        for field in ("compression","shear"):
            first,last = [e for e in events if e["grid"]==grid and e["field"]==field
                          and e["direction"]==1 and e["face"] in (15*n,16*n)]
            if last["face"]<=first["face"] or last["lower"]<=first["upper"]:
                raise ValueError("Ambiguous common-radius passage")
            seconds = last["elapsed"]-first["elapsed"]
            yield dict(grid=grid,field=field,lower=last["lower"]-first["upper"],
                       seconds=seconds,upper=last["upper"]-first["lower"],
                       speed=(last["radius"]-first["radius"])*R_SUN/seconds)


def overlap(records):
    for grid in ("coarse","fine","fine_common"):
        for field in ("compression","shear"):
            rows = [a for a,_,_ in records if a["grid"]==grid and a["field"]==field]
            def count(key):
                return sum(r["left"]<=r[key]<=r["right"] for r in rows)
            yield dict(grid=grid,field=field,steps=len(rows),
                       sonic=count("sonic"),molecular=count("molecular"))


if __name__=="__main__":
    base,f,g,out = map(Path,sys.argv[1:5])
    if len(sys.argv)!=8:
        raise SystemExit("Expected PAIRED COARSE FINE OUT EARLY101 EARLY137 EARLY209")
    marks = read(base.parents[2]/"graded-start/quarter/sonic/events.csv")
    early = [row for folder in map(Path,sys.argv[5:]) for row in central(folder,marks)]
    if [r["nz"] for r in early]!=[101,101,137,137,209,209]:
        raise ValueError("Expected three nested grids")
    records = list(profiles(base,f,"coarse",1))+list(profiles(base,g,"fine",2))
    out.mkdir()
    write(out/"early.csv",early)
    events = list(crossings(records))
    write(out/"events.csv",events)
    write(out/"passage.csv",list(passage(events)))
    write(out/"overlap.csv",list(overlap(records)))
    write(out/"profiles.csv",[row for row,_,_ in records])
