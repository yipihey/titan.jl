"""Check central homology and the integrated continuity equation from accepted endpoints."""
import csv
import math
from pathlib import Path
import sys

from nested_clock import history, elapsed, bracket
from profiles import checkpoint
from gravity import G


def sample(arrays, edge, tff):
    r,u,d,temp = arrays
    if (not len(r)==len(u)==len(d)+1==len(temp)+1 or r[0]!=0 or u[0]!=0 or
        not all(b>a for a,b in zip(r,r[1:])) or not 1<=edge<len(r)):
        raise ValueError("invalid central grid")
    rate = [tff*u[i]/r[i] for i in range(1,edge+1)]
    if not (all(map(math.isfinite,rate)) and min(d)>0 and min(temp)>0):
        raise ValueError("invalid state")
    return (rate[0],rate[-1],max(abs(v-rate[0]) for v in rate),
            d[0],max(abs(v/d[0]-1) for v in d[:edge]),
            temp[0],max(abs(v/temp[0]-1) for v in temp[:edge]))


def continuity(points):
    # Integrate d ln rho / d(t/tff) = -3 tff u/r at a regular origin.
    integral = 0.
    x,h,*_ = points[0]
    yield 0.,0.
    for point in points[1:]:
        t,g = point[:2]
        if t<=x:
            raise ValueError("invalid times")
        integral -= 1.5*(h+g)*(t-x)
        yield math.log(point[4]/points[0][4]),integral
        x,h = t,g


def track(root,nz,tff,age,outer_radius):
    times = history(root)
    lo,hi,f = bracket(times,(tff*age,0.))
    edge = {209:140,233:164}[nz]
    data = []
    for i in range(hi+1):
        _,arrays = checkpoint(root,i,nz,("r","u","rho","T"))
        if arrays[0][edge]!=outer_radius or len(arrays[2])!=nz:
            raise ValueError("different comparison radius or mesh")
        data.append((elapsed(times[i],times[0])/tff,*sample(arrays,edge,tff)))
    if lo!=hi:
        data[-1]=(age,*(a+f*(b-a) for a,b in zip(data[lo][1:],data[hi][1:])))
    return data


def report(base,trial,age):
    _,(r,d) = checkpoint(base,0,209,("r","rho"))
    tff = math.sqrt(3*math.pi/(32*G*d[0]))
    for nz,root in ((209,base),(233,trial)):
        data = track(root,nz,tff,age,r[140])
        # Match physical ages using one reference clock. Each density
        # history is normalized to its own measured initial central value.
        for i,(p,(observed,integral)) in enumerate(zip(data,continuity(data),strict=True)):
            yield (nz,i,*p,observed,integral,observed-integral)


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("nz sample age_tff central_rate edge_rate max_rate_delta rho_c max_rho_spread T_c max_T_spread log_rho_change integrated residual".split())
    writer.writerows(report(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3])))
