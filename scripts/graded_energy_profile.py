"""Contrast specific energies in the central and ninth common radial bands."""
import csv
from itertools import groupby
from math import fsum
from pathlib import Path
import sys

from compare_line_profiles import write_table
from graded_force_rate import face_value, flux
from graded_inner_advection import integrate
from graded_inner_heat import history

ENERGIES = ("e","inventory","binding","ion")
FIELDS = (*ENERGIES,"T","xH2")


def read(path):
    with path.open() as f:
        return [dict(sha=x["sha"],**{k:float(v) for k,v in x.items() if k!="sha"})
                for x in csv.DictReader(f)]


def band(rows,n,j):
    part = rows[(j-1)*n:j*n]
    mass = fsum(r["mass"] for r in part)
    return dict(radius=part[-1]["r"],mass=mass,
                **{k:fsum(r["mass"]*r[k] for r in part)/mass for k in FIELDS})


def profiles(folder,data):
    for label,n,nz in (("J",2,137),("Q",4,209)):
        rows = read(folder/(label+".csv"))
        for name in ("core.csv","dense.csv"):
            with (data/name).open() as f:
                for pin in csv.DictReader(f):
                    if int(pin["nz"])!=nz:
                        continue
                    sides = []
                    for side in ("left","right"):
                        cells = [r for r in rows if r["step"]==int(pin[side]) and r["nz"]==nz]
                        if [r["k"] for r in cells]!=list(range(1,9*n+3)):
                            raise ValueError("Missing or duplicate shell")
                        sides.append([band(cells,n,j) for j in (1,9)])
                    w = float(pin["weight"])
                    for j,(a,b) in zip((1,9),zip(*sides),strict=True):
                        if a["radius"]!=b["radius"]:
                            raise ValueError("Moving face")
                        fraction = w*b["mass"]/((1-w)*a["mass"]+w*b["mass"])
                        def blend(k):
                            return a[k]+fraction*(b[k]-a[k])
                        yield dict(log_nH=int(pin["log_nH"]),nz=nz,band=j,radius=a["radius"],
                                   **{k:blend(k) for k in FIELDS},
                                   direct=a["e"]+w*(b["e"]-a["e"]))


def transport(cells,n):
    r = [0.]+[x["r"] for x in cells]
    u = [0.]+[x["u"] for x in cells]
    e = [x["e"] for x in cells]
    rho = [x["rho"] for x in cells]
    mdot,weight = [0.],[0.]
    for j in range(1,9*n+1):
        if u[j]>=0:
            raise ValueError("Expected inflow")
        mdot.append(flux(r,u,rho,j))
        # Freeze the native limiter for all components so the split is additive.
        jump = e[j-1]-e[j]
        weight.append((face_value(r,u,e,j)-e[j])/jump if jump else 0.)
    for band_id in range(1,10):
        indices = range((band_id-1)*n,band_id*n)
        mass = fsum(cells[k]["mass"] for k in indices)
        def rate(key):
            def face(j,k):
                if j==0:
                    return 0.
                donor = cells[j][key]
                return mdot[j]*((donor-cells[k][key])+weight[j]*(cells[j-1][key]-donor))
            return fsum(face(k,k)-face(k+1,k) for k in indices)/mass
        yield dict(band=band_id,**{key:rate(key) for key in ENERGIES})


def advected(folder,rates):
    for label,n in (("J",2),("Q",4)):
        path = rates/label/"rates.csv"
        clock = {x["step"]:x for x in history(path,n) if x["band"]==1}
        with path.open() as f:
            pins = {int(x["step"]):x["sha"] for x in csv.DictReader(f)}
        points = []
        for step,group in groupby(read(folder/(label+".csv")),lambda x:int(x["step"])):
            if step not in clock:
                continue
            cells = list(group)
            if ([x["k"] for x in cells]!=list(range(1,9*n+3)) or
                    any(x["sha"]!=pins[step] for x in cells)):
                raise ValueError("Different energy profile")
            for row in transport(cells,n):
                points.append(dict(step=step,nH=clock[step]["nH"],seconds=clock[step]["seconds"],**row))
        for j in range(1,10):
            yield dict(nz=65+36*n,band=j,**integrate([x for x in points if x["band"]==j],ENERGIES))


if __name__=="__main__":
    command = {"profiles":profiles,"advection":advected}[sys.argv[1]]
    write_table(sys.stdout,list(command(*map(Path,sys.argv[2:]))))
