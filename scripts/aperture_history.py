"""Compare nested collapse histories at fixed enclosed gas masses.

The crossing coordinate is a mass inside a shared spherical aperture.
Linear interpolation of recorded observables is for analysis only.
"""
from itertools import pairwise
from math import fsum
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import save

YEAR = 31557600.


def elapsed(a,b):
    return fsum((b["time_s"],-a["time_s"],b["time_lo_s"],-a["time_lo_s"]))


def series(path):
    by_step = {}
    for row in rows(path):
        step,face = row["step"],row["face"]
        check(int(step)==step and int(face)==face and row["enclosed"]>0,"Bad measurement")
        step,face = int(step),int(face)
        group = by_step.setdefault(step,{})
        check(face not in group,"Duplicate face")
        group[face] = row
    sequence = list(by_step.values())
    grid = list(sequence[0])
    check(len(sequence)>=2 and grid==sorted(grid),"Expected ordered radii and two states")
    for group in sequence:
        check(list(group)==grid,"Missing face")
        for k in grid:
            x,y = group[k],sequence[0][k]
            check((x["native"],x["r_Rsun"])==(y["native"],y["r_Rsun"]) and
                  (x["time_s"],x["time_lo_s"])==(group[grid[0]]["time_s"],group[grid[0]]["time_lo_s"]),
                  "Changed radius or clock")
        for a,b in pairwise(group.values()):
            check(a["r_Rsun"]<b["r_Rsun"] and a["enclosed"]<b["enclosed"],"Nonpositive shell")
    for a,b in pairwise(sequence):
        check(b[grid[0]]["step"]==a[grid[0]]["step"]+1 and
              elapsed(a[grid[0]],b[grid[0]])>0,"Incomplete history")
    return sequence


def crossing(sequence,k,mass):
    # Require one rising crossing. Do not silently choose among rebounds.
    check(sequence[0][k]["enclosed"]<mass<=sequence[-1][k]["enclosed"],"Mass outside window")
    hits = [(a,b) for a,b in pairwise(sequence) if a[k]["enclosed"]<mass<=b[k]["enclosed"]]
    check(len(hits)==1,"Repeated crossing")
    a,b = hits[0]
    x,y = a[k],b[k]
    f = (mass-x["enclosed"])/(y["enclosed"]-x["enclosed"])
    def blend(face,key):
        return fsum(((1-f)*a[face][key],f*b[face][key]))
    info = dict(face=k,r_Rsun=x["r_Rsun"],target=mass,left=int(x["step"]),right=int(y["step"]),
                fraction=f,width_s=elapsed(x,y))
    return (x,y,f), info, blend, a, b


def timing(start, end):
    a,b,f = start
    c,d,g = end
    lo,hi = elapsed(b,c),elapsed(a,d)
    dt = fsum((elapsed(a,c),-f*elapsed(a,b),g*elapsed(c,d)))
    return dt,lo,hi


def intervals(seq,k,targets,name):
    events,changes = [],[]
    previous = None
    for mass in targets:
        stamp,info,blend,a,b = crossing(seq,k,mass)
        event = dict(grid=name,**info,**{key:blend(k,key) for key in
                     ("T_c","T_mass_K","xH2_mass","u_outer_cm_s","static","static_abs","pressure",
                      "radiation","viscosity","advection","net","net_absolute")})
        events.append(event)
        if previous is not None:
            old,m0,prev,first,last = previous
            dt,lo,hi = timing(old,stamp)
            check(lo>0,"Crossing brackets overlap")
            for j in a:
                dm = blend(j,"enclosed")-prev(j,"enclosed")
                before = [r[j]["enclosed"] for r in (first,last)]
                after = [r[j]["enclosed"] for r in (a,b)]
                dmlo,dmhi = min(after)-max(before),max(after)-min(before)
                if j==k:
                    # The anchor mass is fixed by definition at both events.
                    dm = dmlo = dmhi = mass-m0
                rates = [d*YEAR/t for d in (dmlo,dmhi) for t in (lo,hi)]
                changes.append(dict(grid=name,anchor=k,m0=m0,m1=mass,dt_s=dt,dt_min=lo,dt_max=hi,
                                    face=j,r_Rsun=a[j]["r_Rsun"],dm=dm,rate=dm*YEAR/dt,
                                    rate_min=min(rates),rate_max=max(rates)))
        previous = stamp,mass,blend,a,b
    return events,changes


def compare(base,fine,out,anchors,targets):
    check(anchors and sorted(set(anchors))==anchors and len(targets)>1 and
          sorted(set(targets))==targets,"Invalid comparison")
    x,y = series(base),series(fine)
    def radii(seq):
        return [(k,r["r_Rsun"]) for k,r in seq[0].items()]
    check(radii(x)==radii(y),"Different physical apertures")
    events,changes,lags = [],[],[]
    for k in anchors:
        for name,seq in (("base",x),("fine",y)):
            a,b = intervals(seq,k,targets,name)
            events.extend(a)
            changes.extend(b)
        for mass in targets:
            delta,lo,hi = timing(crossing(y,k,mass)[0],crossing(x,k,mass)[0])
            lags.append(dict(face=k,r_Rsun=x[0][k]["r_Rsun"],mass=mass,
                             base_minus_fine_s=delta,lower_s=lo,upper_s=hi))
    out.mkdir()
    for name,table in (("crossings",events),("rates",changes),("lags",lags)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:4]),list(map(int,sys.argv[4].split(","))),list(map(float,sys.argv[5:])))
