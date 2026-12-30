"""Resolve pressure spacing and momentum reversals on the early z19 cloud."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_acoustics import dual_mass, sound_speed
from force_window import saved_frames, TERMS
from profiles import checkpoint
from nested_clock import history, elapsed
from gravity import G


def pressure_spacing(f,s,i):
    # The primordial CR residual uses c_s² = 5p/(3ρ). Recover the
    # pressure binade only. Never subtract two Mach-derived pressures.
    cs = sound_speed(f,s,i)
    if cs is None:
        raise ValueError("sound speed unresolved")
    pt = f["cv_PtP"][i]
    if not (0<=pt<math.inf):
        raise ValueError("missing turbulent pressure")
    p = .6*s["rho"][i]*cs**2*(1+pt)
    # Two powers of inverse Mach and one turbulent ratio from Float32.
    # Allow for all three rounded inputs and final arithmetic.
    eps = 2**-24
    lo,hi = math.ulp(p*(1-eps)**4),math.ulp(p*(1+eps)**4)
    if lo!=hi:
        raise ValueError("pressure binade ambiguous")
    return p,lo


def measure(f,s,k,tff):
    j=k-1
    r=s["r"][k]
    mass=dual_mass(s,k)
    inward=-f["mom_gravity"][j]
    if min(inward,r,mass)<=0:
        raise ValueError("invalid face")
    pl,sl=pressure_spacing(f,s,j)
    ph,sh=pressure_spacing(f,s,k)
    spacing=min(sl,sh)
    factor=mass/(4*math.pi*r*r*spacing)
    terms=[f["mom_"+key][j]/inward for key in TERMS]
    if not all(map(math.isfinite,terms)) or abs(math.fsum(terms[:-1])-terms[-1])>2**-24*math.fsum(map(abs,terms))/(1-2**-24):
        raise ValueError("force sum mismatch")
    return (r,s["u"][k]*tff/r,inward*factor,f["mom_pressure"][j]*factor,*terms[1:],max(pl,ph)*2**-52/(inward*factor*spacing))


def report(root,nz,last):
    with (root/"config.toml").open("rb") as fp:
        m=tomllib.load(fp)["microphysics"]
    if (m["eos"],m["kinetics"])!=("free_energy","primordial_coupled"):
        raise ValueError("incompatible sound speed")
    times=history(root)
    for i,t,f in saved_frames(root,0,last):
        keys=("r","u","rho","T")
        _,data=checkpoint(root,i,nz,keys)
        s=dict(zip(keys,data))
        if i==0:
            tff=math.sqrt(3*math.pi/(32*G*s["rho"][0]))
            grid=s["r"]
        if t!=times[i][0] or grid!=s["r"] or len(grid)!=nz+1:
            raise ValueError("different clock or grid")
        for k in range(1,191):
            j=k+min(24,max(0,k-116)) if nz==233 else k
            yield (nz,i,elapsed(times[i],times[0])/tff,k,j,*measure(f,s,j,tff))


if __name__=="__main__":
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("nz step age_tff parent_shell shell radius_cm rate gravity_units pressure_units pressure radiation viscosity advection net precision".split())
    for nz,root in zip((209,233),sys.argv[1:],strict=True):
        writer.writerows(report(Path(root),nz,77))
