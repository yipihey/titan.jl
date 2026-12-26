"""Separate energy profile and flow effects in the central advection comparison."""
import csv
from itertools import groupby, pairwise
from math import fsum
from pathlib import Path
import sys

from compare_cloud_forces import R_SUN
from compare_cloud_states import shell_volume
from compare_line_profiles import write_table
from graded_drain import restrict
from graded_force_rate import face_value, flux
from graded_inner_heat import history
from graded_ledger import read
from graded_pressure_projection import bracket


def paired(z):
    """Preserve shell mass, internal energy and velocities at retained faces."""
    p = restrict(z,4,2,parents=10)
    p["e"] = [fsum(z["mass"][i]*z["e"][i] for i in (k,k+1))/fsum(z["mass"][k:k+2])
              for k in range(0,40,2)]
    p["mass"] = [fsum(z["mass"][k:k+2]) for k in range(0,40,2)]
    return p


def power(z,e,k):
    """Advection into cell k after subtracting e times the continuity equation."""
    r,u,rho = z["r"],z["u"],z["rho"]
    def transport(i):
        if i==0:
            return 0.
        return flux(r,u,rho,i)*(face_value(r,u,e,i)-e[k])
    return transport(k)-transport(k+1)


def profiles(folder,rates,n):
    nz = 65+36*n
    path = rates/("J" if n==2 else "Q")/"rates.csv"
    clocks = {x["step"]:x for x in history(path,n) if x["band"]==1}
    with path.open() as stream:
        ref = {(int(x["step"]),int(x["k"])):x for x in csv.DictReader(stream)}
    for step,g in groupby(read(folder/str(nz)/"zones.csv"),lambda x:int(x["step"])):
        if step not in clocks:
            continue
        rows = list(g)[:10*n]
        if [x["k"] for x in rows]!=list(range(1,10*n+1)):
            raise ValueError("Incomplete profile")
        z = {key:[x[key] for x in rows] for key in ("rho","e")}
        z["r"] = [0.]+[x["r"]*R_SUN for x in rows]
        z["u"] = [0.]+[x["u"] for x in rows]
        z["mass"] = [x["rho"]*shell_volume(a,b) for x,(a,b) in zip(rows,pairwise(z["r"]),strict=True)]
        native,errors = [],[]
        for k in range(9*n):
            x = ref[step,k+1]
            if (rows[k]["rho"],rows[k]["T"],rows[k]["u"])!=tuple(float(x[key]) for key in ("rho","T","v")):
                raise ValueError("Profile mismatch")
            native.append(power(z,z["e"],k))
            actual = float(x["advection"])
            if not actual:
                raise ValueError("Relative validation requires nonzero reference advection")
            errors.append(abs(native[-1]-actual)/abs(actual))
        yield dict(clocks[step],state=paired(z) if n==4 else z,native=native,masses=z["mass"],errors=errors)


def sample(data,other,n,band):
    for x in data:
        if not other[0]["nH"] < x["nH"] <= other[-1]["nH"]:
            continue
        a,b,w = bracket(other,x["nH"])
        z = x["state"]
        if z["r"]!=a["state"]["r"] or z["r"]!=b["state"]["r"]:
            raise ValueError("Nonmatching profiles")
        low,high = a["state"],b["state"]
        swapped = [l+w*(h-l) for l,h in zip(low["e"],high["e"],strict=True)]
        conservative = [((1-w)*m0*l+w*m1*h)/((1-w)*m0+w*m1)
                        for l,h,m0,m1 in zip(low["e"],high["e"],low["mass"],high["mass"],strict=True)]
        s = slice((band-1)*n,band*n)
        mass = fsum(x["masses"][s])
        def rate(e):
            return fsum(power(z,e,k) for k in (2*band-2,2*band-1))/mass
        yield dict(step=x["step"],nH=x["nH"],seconds=x["seconds"],
                   native=fsum(x["native"][s])/mass,common=rate(z["e"]),swapped=rate(swapped),
                   conservative=rate(conservative))


def integrate(rows,keys=("native","common","swapped","conservative")):
    def endpoint(target):
        a,b,w = bracket(rows,target)
        return {k:a[k]+w*(b[k]-a[k]) for k in a}
    points = [endpoint(1e22),*(x for x in rows if 1e22<x["nH"]<2e22),endpoint(2e22)]
    def integral(key):
        return fsum((b["seconds"]-a["seconds"])*(a[key]+b[key])/2 for a,b in pairwise(points))
    return dict(elapsed=points[-1]["seconds"]-points[0]["seconds"],
                **{key:integral(key) for key in keys})


def compare(folder,rates):
    j,q = (list(profiles(folder,rates,n)) for n in (2,4))
    for data,other,n in ((j,q,2),(q,j,4)):
        for band in range(1,10):
            rows = list(sample(data,other,n,band))
            errors = [e for x in data for e in x["errors"][(band-1)*n:band*n]]
            yield dict(nz=65+36*n,band=band,checks=len(errors),max_error=max(errors),**integrate(rows))


if __name__=="__main__":
    write_table(sys.stdout,list(compare(*map(Path,sys.argv[1:]))))
