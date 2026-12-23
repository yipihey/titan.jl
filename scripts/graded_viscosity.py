"""Match fixed-volume viscous heating by first upward central density crossing."""
from collections import namedtuple
from fractions import Fraction
from itertools import groupby, pairwise
from math import fsum, isfinite, log10, pi, sqrt
from pathlib import Path
import sys

from audit_inner_density import M_H
from compare_cloud_forces import R_SUN
from compare_line_profiles import write_table
from graded_ledger import read
from graded_timestep import read as records


Snapshot = namedtuple("Snapshot","step time logn radii powers error sha")


def heat(a,b):
    # Independent endpoint calculation for the graded cloud viscosity settings.
    l,r = a["r"]*R_SUN,b["r"]*R_SUN
    u,v = a["u"],b["u"]
    shear = (v-u)/(r-l) - (v/r+u/l)/2
    div = 3*(r*r*v-l*l*u)/(r**3-l**3)
    stress = (4/3)*b["rho"]*(2*(r-l))**2*min(0,div)*min(0,shear)
    return -4*pi*((r+l)/2)**3*stress*(v/r-u/l)


def profiles(zones,rates,n):
    z = {(r["step"],r["k"]):r for r in read(zones)}
    shells = range(10*n+1,19*n+1)
    for step,group in groupby(records(rates),lambda r:int(r["step"])):
        rows = list(group)
        if [int(r["k"]) for r in rows]!=list(shells) or len({
                (r["time"],r["time_lo"],r["sha"]) for r in rows})!=1:
            raise ValueError("Incomplete or mixed snapshot")
        radii = [z[step,k]["r"] for k in range(10*n,19*n+1)]
        powers = [float(r["viscous"]) for r in rows]
        if any(p<0 or not isfinite(p) for p in powers):
            raise ValueError("Invalid heating")
        error = fsum(abs(p-heat(z[step,k-1],z[step,k])) for k,p in zip(shells,powers))
        row = rows[0]
        time = Fraction(float(row["time"]))+Fraction(float(row["time_lo"]))
        yield Snapshot(step,time,log10(z[step,1]["rho"]/M_H),radii,powers,error/fsum(powers),row["sha"])


def moments(radii,powers):
    total = fsum(powers)
    center = fsum(p*(l+r)/2 for (l,r),p in zip(pairwise(radii),powers))/total
    # Uniform power per unit radius inside each finite shell.
    var = fsum(p*(((l+r)/2-center)**2+(r-l)**2/12)
               for (l,r),p in zip(pairwise(radii),powers))/total
    return total,center,sqrt(var)


def compare(samples,stride=1):
    grid = samples[0].radii
    if any(a.step+1!=b.step or a.time>=b.time or b.radii!=grid for a,b in pairwise(samples)):
        raise ValueError("Expected consecutive fixed-grid endpoints")
    energy = 0.
    start = samples[0].time
    targets = iter(i/10 for i in range(221,227))
    target = next(targets)
    if samples[0].logn>=target:
        raise ValueError("Missing lower bracket")
    subset = samples[:-1:stride]+samples[-1:]
    for a,b in pairwise(subset):
        dt = float(b.time-a.time)
        p0,p1 = fsum(a.powers),fsum(b.powers)
        while a.logn<target<=b.logn:
            f = (target-a.logn)/(b.logn-a.logn)
            powers = [(1-f)*x+f*y for x,y in zip(a.powers,b.powers)]
            power,center,width = moments(grid,powers)
            elapsed = float(a.time-start)+f*dt
            integral = energy+f*dt*(p0+power)/2
            if target==22.1:
                t0,e0 = elapsed,integral
            yield dict(logn=target,step=a.step,fraction=f,seconds=elapsed-t0,erg=integral-e0,
                       erg_s=power,center_Rsun=center,rms_Rsun=width,sha0=a.sha,sha1=b.sha)
            target = next(targets,None)
            if target is None:
                return
        energy += dt*(p0+p1)/2
    raise ValueError("Missing upper bracket")


if __name__=="__main__":
    zones,rates = map(Path,sys.argv[1:])
    rows = []
    for name,n in (("101",1),("137",2),("209",4)):
        samples = list(profiles(zones/name/"zones.csv",rates/name/"rates.csv",n))
        faces = samples[0].radii[::n]
        if n==1:
            common = faces
        if common!=faces:
            raise ValueError("Different physical volume")
        print(name,"max relative L1 discrepancy",max(s.error for s in samples),file=sys.stderr)
        for row,half in zip(compare(samples),compare(samples,2),strict=True):
            rows.append(dict(nz=name,**row,stride2_erg=half["erg"]))
    write_table(sys.stdout,rows)
