"""Decompose changes of fixed-face inflow across nested Eulerian grids."""
from math import fsum, isclose, pi
from pathlib import Path
import sys

from graded_drain import restrict
from graded_force_rate import face_value
from graded_inflow import (FACES, M_SUN, YEAR, R_SUN, crossing, file_digest,
                           read, table, time_mean, write)

FIELDS = ("speed","density","rate","rebinned","centroid")


def spherical_centres(r):
    """Mean radius under r² dr, cancelling the shell width analytically."""
    if r[0]!=0 or any(a>=b for a,b in zip(r,r[1:])):
        raise ValueError("Expected ordered spheres")
    return [0.75*(a+b)*(a*a+b*b)/(a*a+a*b+b*b) for a,b in zip(r,r[1:])]


def profiles(root,n,states):
    """Reconstruct a native face and the same face after restriction by two."""
    for s in states:
        p = root/"ck"/f"ck_{int(s['step']):09d}.h5"
        if file_digest(p)!=s["sha"]:
            raise ValueError("Different checkpoint")
        _,_,z = read(p,precise=True,include_h2=False)
        if file_digest(p)!=s["sha"] or z["rho"][0]!=float(s["rho"]):
            raise ValueError("Invalid state")
        m = max(1,n//2)
        reduced = restrict(z,n,m,parents=max(FACES)+2) if n>1 else z
        common = restrict(z,n,1,parents=1)["rho"][0]
        centres = spherical_centres(z["r"])
        for face in FACES:
            j = n*face
            r = z["r"][j]
            speed = -z["u"][j]
            density = face_value(z["r"],z["u"],z["rho"],j)
            alternate = face_value(z["r"],z["u"],z["rho"],j,centres=centres)
            coarse = face_value(reduced["r"],reduced["u"],reduced["rho"],m*face)
            factor = 4*pi*r*r*YEAR/M_SUN
            yield dict(face=face,radius=r/R_SUN,elapsed=float(s["elapsed"]),
                       central=z["rho"][0],common=common,speed=speed,density=density,
                       rate=factor*speed*density,rebinned=factor*speed*coarse,
                       centroid=factor*speed*alternate)


def moments(rows,clock,lo=0.010,hi=0.013):
    seq = [r|dict(rho=r[clock]) for r in rows]
    a,b = [crossing(seq,v,True,("elapsed",*FIELDS)) for v in (lo,hi)]
    knots = [a,*(r for r in seq if lo<r["rho"]<hi),b]
    return dict(radius=rows[0]["radius"],dt=b["elapsed"]-a["elapsed"],
                **{k:time_mean(knots,k) for k in FIELDS})


def decompose(a,b):
    """Symmetric product difference, with covariance and sampling remainder."""
    if a["radius"]!=b["radius"]:
        raise ValueError("Unmatched face")
    factor = 4*pi*(a["radius"]*R_SUN)**2*YEAR/M_SUN
    speed = factor*(b["speed"]-a["speed"])*(a["density"]+b["density"])/2
    density = factor*(b["density"]-a["density"])*(a["speed"]+b["speed"])/2
    change = b["rate"]-a["rate"]
    return dict(change=change,velocity_term=speed,density_term=density,
                covariance=fsum((change,-speed,-density)),
                reconstruction=b["rate"]-b["rebinned"],profile=b["rebinned"]-a["rate"])


def main(roots,data,out):
    states = table(data/"states.csv")
    reference = {(int(s["run"]),int(s["face"])):s for s in table(data/"rates.csv")}
    averages,terms = [],[]
    prior = {}
    for root,run,n in zip(roots,(106,107,108),(1,2,4),strict=True):
        samples = list(profiles(root,n,[s for s in states if int(s["run"])==run]))
        for face in FACES:
            rows = [s for s in samples if s["face"]==face]
            for clock in ("central","common"):
                b = moments(rows,clock)
                r = reference[run,face]
                if b["radius"]!=float(r["radius"]) or (clock=="central" and
                        not isclose(b["rate"],float(r["trapezoid"]),rel_tol=1e-14)):
                    raise ValueError("Mismatch with inflow ledger")
                keys = dict(run=run,face=face,clock=clock)
                averages.append(keys|b)
                if n>1:
                    terms.append(keys|decompose(prior[face,clock],b))
                prior[face,clock] = b
    out.mkdir()
    write(out/"moments.csv",averages)
    write(out/"terms.csv",terms)


if __name__=="__main__":
    main(list(map(Path,sys.argv[1:4])),Path(sys.argv[4]),Path(sys.argv[5]))
