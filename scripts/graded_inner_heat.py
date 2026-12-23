"""Compare instantaneous gas heating in the same nine inner shells."""
import csv
import argparse
from fractions import Fraction
from itertools import groupby, pairwise
from math import fsum, isfinite
from pathlib import Path
import sys

from audit_inner_density import M_H, X
from compare_line_profiles import write_table
from graded_pressure_projection import bracket
from graded_wall_heat import TERMS


def history(path,n):
    start = None
    with path.open() as stream:
        for step,g in groupby(csv.DictReader(stream),lambda r:int(r["step"])):
            raw = list(g)
            if ([int(x["k"]) for x in raw]!=list(range(1,9*n+1)) or
                    len({(x["sha"],x["time"],x["time_lo"]) for x in raw})!=1):
                raise ValueError("Incomplete or mixed snapshot")
            cells = [{k:float(v) for k,v in x.items() if k!="sha"} for x in raw]
            clock = Fraction(cells[0]["time"])+Fraction(cells[0]["time_lo"])
            if start is None:
                start = clock
            elif step!=previous+1:
                raise ValueError("Missing step")
            previous = step
            for j in range(9):
                band = cells[j*n:(j+1)*n]
                mass = fsum(x["mass"] for x in band)
                volume = fsum(x["mass"]/x["rho"] for x in band)
                powers = {k:fsum(x[k] for x in band) for k in (*TERMS,"remainder","total")}
                row = dict(step=step,seconds=float(clock-start),band=j+1,mass=mass,volume=volume,nH=X*mass/(M_H*volume),
                           mT=fsum(x["mass"]*x["T"] for x in band),**powers)
                if not all(map(isfinite,row.values())) or min(volume,mass,row["mT"])<=0:
                    raise ValueError("Invalid shell")
                yield row


def match(rows,nz,target,local):
    for band in range(1,10):
        values = [x for x in rows if x["band"]==band]
        clock = values if local else [x for x in rows if x["band"]==1]
        if not all(a["nH"]<b["nH"] for a,b in pairwise(clock)):
            raise ValueError("Expected rising density")
        a,b,w = bracket(clock,target)
        i = a["step"]-values[0]["step"]
        l,h = values[i:i+2]
        if (l["step"],h["step"])!=(a["step"],b["step"]):
            raise ValueError("Missing bracket")
        def at(k):
            return l[k]+w*(h[k]-l[k])
        mass = at("mass")
        direct = (1-w)*l["mT"]/l["mass"]+w*h["mT"]/h["mass"]
        yield dict(nz=nz,match="local" if local else "central",target=target,band=band,
                   left=l["step"],right=h["step"],weight=w,seconds=at("seconds"),volume=at("volume"),
                   nH=X*mass/(M_H*at("volume")),T=at("mT")/mass,T_direct=direct,
                   **{k:(1-w)*l[k]/l["mass"]+w*h[k]/h["mass"] for k in (*TERMS,"remainder","total")})


def integrate(rows,nz):
    first,last = [list(match(rows,nz,target,False)) for target in (1e22,2e22)]
    for a,b in zip(first,last,strict=True):
        keys = (*TERMS,"remainder","total")
        interior = [dict(seconds=x["seconds"],**{k:x[k]/x["mass"] for k in keys})
                    for x in rows if x["band"]==a["band"] and a["seconds"]<x["seconds"]<b["seconds"]]
        for stride in (1,2):
            pairs = list(pairwise([a,*interior[::stride],b]))
            if any(l["seconds"]>=h["seconds"] for l,h in pairs):
                raise ValueError("Invalid clock")
            def integral(k):
                return fsum((h["seconds"]-l["seconds"])*(l[k]+h[k])/2 for l,h in pairs)
            yield dict(nz=nz,band=a["band"],stride=stride,elapsed=b["seconds"]-a["seconds"],
                       **{k:integral(k) for k in keys})


def compare(folder,integrals):
    for name,n in (("J",2),("Q",4)):
        rows = list(history(folder/name/"rates.csv",n))
        if integrals:
            yield from integrate(rows,65+36*n)
            continue
        for target in (1e22,1.4e22,2e22):
            yield from match(rows,65+36*n,target,False)
            if target<2e22:
                yield from match(rows,65+36*n,target,True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--integrate",action="store_true")
    args = parser.parse_args()
    write_table(sys.stdout,list(compare(args.folder,args.integrate)))
