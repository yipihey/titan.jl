"""Locate the first-step stationary inward error by source shell.

The TR and BDF implicit sweeps have the same optical length in exact
arithmetic. Back-propagate the mean and exit weights across both sweeps
so each local defect is counted once. No coupled or time-varying sources.
"""
import csv
from decimal import Decimal as D, localcontext
from pathlib import Path
import sys

from cloud_ray_balance import weights
from check_native_cloud_lw import read, require


def contributions(medium, target, dt):
    r = [D(0)] + [s["r"] for s in medium]
    grid = weights(r)
    k = target-1
    root = D(2).sqrt()
    invh = 1/(D(29979245800)*dt*(1-root/2))
    # TR endpoint = 2*stage - old. The BDF history multiplies the
    # endpoint by 1/(gamma*(2-gamma)).
    gain = 2/((2-root)*root)
    base = medium[k]["bath"]/2
    total = [[D(0),D(0)] for _ in medium]
    for j,(_,volume) in enumerate(grid[k]):
        incident = D(0)
        segments = []
        for i in reversed(range(k,len(medium))):
            _,fraction = grid[i][j]
            length = 4*fraction*(r[i+1]**3-r[i]**3)/(3*(r[j+1]**2-r[j]**2))
            chi, q = medium[i]["chi"],medium[i]["q"]
            x = chi*length
            y = invh*length
            trans = (-x).exp()
            exit0 = trans*incident+(1-trans)*q/chi
            mean0 = q/chi+(incident-q/chi)*(1-trans)/x
            if i==k:
                base += volume*mean0
            # Implicit solution using the exact stationary MEAN as old
            # intensity everywhere, with the exact incident illumination.
            t = (-(x+y)).exp()
            w = (1-t)/(x+y)
            source = (q+invh*mean0)/(chi+invh)
            dx = t*incident+(1-t)*source-exit0
            dm = w*incident+(1-w)*source-mean0
            segments.append((i,t,w,y/(x+y),dx,dm))
            incident = exit0

        tr_exit = bdf_exit = D(0)
        for i,t,w,f,dx,dm in reversed(segments):
            bdf_mean = volume if i==k else D(0)
            tr_mean = gain*f*((1-t)*bdf_exit+(1-w)*bdf_mean)
            total[i][0] += tr_exit*dx+tr_mean*dm
            total[i][1] += bdf_exit*dx+bdf_mean*dm
            tr_exit = t*tr_exit+w*tr_mean
            bdf_exit = t*bdf_exit+w*bdf_mean
    return base,total[k:]


def report(root):
    medium = [{k:D(float(v)) for k,v in row.items()} for row in read(root/"medium.csv")]
    require([s["k"] for s in medium]==list(range(1,102)) and
            all(s["chi"]>0 and s["bath"]==medium[0]["bath"] for s in medium),"Wrong medium")
    rows = read(root/"history.csv")
    target = 33
    def close(a,b):
        # Absolute roundoff in a shell mean, including summing 33 annuli.
        return abs(a-b)<=64*D(2)**-52*medium[target-1]["inward"]
    by_case = {}
    for row in rows:
        key = tuple(row[k] for k in ("method","initial","steps","step","k"))
        require(key not in by_case and float(row["min_ray"])>=0,"Invalid ray or duplicate row")
        by_case[key] = row
    for n in (1,2,4,8,16,32):
        for method in ("constant","shape","fit"):
            for start in ("stationary","checkpoint"):
                for step in range(1,n+1):
                    for k in range(32,36):
                        row = by_case.pop((method,start,str(n),str(step),str(k)))
                        dt = D(float(row["dt"]))
                        require(dt*n==D(12717.166902468085),"Duration changed")
                        if method!="constant" and start=="stationary" and k==target:
                            require(close(D(float(row["inward"])),medium[k-1]["inward"]),
                                    "Stationary reconstruction changed")
                        if method=="constant" and start=="stationary" and k==target and step==1:
                            measured = D(float(row["inward"]))
        base,parts = contributions(medium,target,dt)
        require(close(base,medium[target-1]["inward"]) and
                close(base+sum(a+b for a,b in parts),measured),"Projection does not explain drift")
        for i,(tr,bdf) in enumerate(parts,target):
            yield dict(steps=n,source=i,tr=float(tr),bdf=float(bdf),change=float(tr+bdf),
                       observed=float(measured-base))
    require(not by_case,"Unexpected sample")


if __name__=="__main__":
    with localcontext() as context:
        context.prec = 64
        rows = list(report(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
