"""Match heating in fixed radial or enclosed-mass bands by central density."""
import argparse
from collections import namedtuple
from fractions import Fraction
from itertools import groupby, pairwise
from math import fsum, isfinite, log10, pi, sqrt, ulp
from pathlib import Path
import sys

from audit_inner_density import M_H
from compare_cloud_forces import R_SUN
from compare_line_profiles import write_table
from graded_ledger import read
from graded_front_frame import M_SUN
from graded_timestep import read as records
from graded_wall_heat import TERMS


Snapshot = namedtuple("Snapshot","step time logn radii powers error sha rates gas",defaults=(None,None))


def core_density(core):
    faces = [0.]+[r["r"] for r in core]
    if any(l>=r for l,r in pairwise(faces)):
        raise ValueError("Unordered central shells")
    return fsum(s["rho"]*(r**3-l**3) for s,(l,r) in zip(core,pairwise(faces)))/faces[-1]**3


def heat(a,b):
    # Independent endpoint calculation for the graded cloud viscosity settings.
    l,r = a["r"]*R_SUN,b["r"]*R_SUN
    u,v = a["u"],b["u"]
    shear = (v-u)/(r-l) - (v/r+u/l)/2
    div = 3*(r*r*v-l*l*u)/(r**3-l**3)
    stress = (4/3)*b["rho"]*(2*(r-l))**2*min(0,div)*min(0,shear)
    return -4*pi*((r+l)/2)**3*stress*(v/r-u/l)


def gas_budget(rows,z,step):
    shells = [int(r["k"]) for r in rows]
    budget = {key:fsum(float(r[key]) for r in rows)
              for key in (*TERMS,"remainder") if key not in ("viscous","advection")}
    budget["transport"] = float(rows[0]["energy_left"])-float(rows[-1]["energy_right"])
    budget["source"] = fsum(float(r["total"])-float(r["advection"]) for r in rows)
    gas = fsum(float(r["mass"])*z[step,k]["e"] for k,r in zip(shells,rows))
    return budget,gas


def project(faces,values,edges,linear):
    """Integrate shell totals onto enclosed-mass bands, preserving cell means."""
    if not all(map(isfinite,(*faces,*values,*edges))) or len(edges)<2:
        raise ValueError("Invalid mass data")
    if len(faces)!=len(values)+1 or any(a>=b for a,b in pairwise(faces)):
        raise ValueError("Invalid mass mesh")
    if edges[0]<faces[0] or edges[-1]>faces[-1] or any(a>=b for a,b in pairwise(edges)):
        raise ValueError("Mass bands outside sampled region or unordered")
    mid = [(a+b)/2 for a,b in pairwise(faces)]
    mean = [v/(b-a) for v,(a,b) in zip(values,pairwise(faces))]
    result = [0.]*(len(edges)-1)
    for i,(a,b) in enumerate(pairwise(faces)):
        slope = 0.
        if linear and 0<i<len(mean)-1:
            left = (mean[i]-mean[i-1])/(mid[i]-mid[i-1])
            right = (mean[i+1]-mean[i])/(mid[i+1]-mid[i])
            if left>0 and right>0 or left<0 and right<0:
                slope = min((left,right),key=abs)
        for j,(l,r) in enumerate(pairwise(edges)):
            lo,hi = max(a,l),min(b,r)
            if hi>lo:
                result[j] += (hi-lo)*(mean[i]+slope*((hi+lo)/2-mid[i]))
    return result


MASS_EDGES = (0.0006,0.0012,0.0018,0.0024,0.0029)


def material(z,rows,sample):
    step = sample.step
    shells = [int(r["k"]) for r in rows]
    faces = [z[step,k]["m"] for k in [shells[0]-1,*shells]]
    # The exported enclosed masses include rounding from conversion to solar units.
    for r,(a,b) in zip(rows,pairwise(faces)):
        if abs(float(r["mass"])/M_SUN-(b-a))>4*(ulp(a)+ulp(b)):
            raise ValueError("Mass coordinate inconsistent with solver shell mass")
    gas = [z[step,k]["e"]*(b-a)*M_SUN for k,(a,b) in zip(shells,pairwise(faces))]
    fields = dict(gas=gas,viscous=sample.powers,
                  compression=[float(r["compression"]) for r in rows],
                  gravity_work=[float(r["gravity_work"]) for r in rows],
                  source=[float(r["total"])-float(r["advection"]) for r in rows])
    for linear in (False,True):
        bands = {k:project(faces,v,MASS_EDGES,linear) for k,v in fields.items()}
        for i,(lo,hi) in enumerate(pairwise(MASS_EDGES)):
            rates = {key:bands[key][i] for key in ("source","compression","gravity_work")}
            yield (lo,hi,linear),sample._replace(radii=None,powers=[bands["viscous"][i]],
                                                rates=rates,gas=bands["gas"][i])


def profiles(zones,rates,n,common_radius=None,mass=False):
    z = {(r["step"],r["k"]):r for r in read(zones)}
    shells = range(10*n+1,19*n+1)
    groups = {}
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
        rho = z[step,1]["rho"]
        budget = gas = None
        if common_radius is not None:
            if z[step,n]["r"]!=common_radius or any(
                    float(r["rho"])!=z[step,k]["rho"] for k,r in zip(shells,rows)):
                raise ValueError("Inconsistent central radius or shell density")
            rho = core_density([z[step,k] for k in range(1,n+1)])
            if any(a["energy_right"]!=b["energy_left"] for a,b in pairwise(rows)):
                raise ValueError("Energy flux discontinuity at a shared face")
        if mass:
            sample = Snapshot(step,time,log10(rho/M_H),radii,powers,error/fsum(powers),row["sha"])
            for key,band in material(z,rows,sample):
                groups.setdefault(key,[]).append(band)
            continue
        for label,left,right in intervals(n,common_radius is not None):
            if common_radius is not None:
                budget,gas = gas_budget(rows[left:right],z,step)
            sample = Snapshot(step,time,log10(rho/M_H),radii[left:right+1],powers[left:right],
                              error/fsum(powers),row["sha"],budget,gas)
            groups.setdefault(label,[]).append(sample)
    return groups


def intervals(n,subdivide):
    yield "all",0,9*n
    if subdivide:
        for i in range(9):
            yield str(11+i),i*n,(i+1)*n


def moments(radii,powers):
    total = fsum(powers)
    if total==0:
        return 0.,None,None
    center = fsum(p*(l+r)/2 for (l,r),p in zip(pairwise(radii),powers))/total
    # Uniform power per unit radius inside each finite shell.
    var = fsum(p*(((l+r)/2-center)**2+(r-l)**2/12)
               for (l,r),p in zip(pairwise(radii),powers))/total
    return total,center,sqrt(var)


def compare(samples,stride=1):
    grid = samples[0].radii
    if any(a.step+1!=b.step or a.time>=b.time or b.radii!=grid for a,b in pairwise(samples)):
        raise ValueError("Expected consecutive fixed-grid endpoints")
    energy = dict.fromkeys(("erg",*(samples[0].rates or {})),0.)
    start = samples[0].time
    targets = iter(i/10 for i in range(221,227))
    target = next(targets)
    if samples[0].logn>=target:
        raise ValueError("Missing lower bracket")
    subset = samples[:-1:stride]+samples[-1:]
    for a,b in pairwise(subset):
        dt = float(b.time-a.time)
        p0 = dict(erg=fsum(a.powers),**(a.rates or {}))
        p1 = dict(erg=fsum(b.powers),**(b.rates or {}))

        def integrated(f):
            return {k:energy[k]+f*dt*(p0[k]+(p1[k]-p0[k])*f/2) for k in energy}
        while a.logn<target<=b.logn:
            f = (target-a.logn)/(b.logn-a.logn)
            powers = [(1-f)*x+f*y for x,y in zip(a.powers,b.powers)]
            power,center,width = moments(grid,powers) if grid is not None else (fsum(powers),None,None)
            elapsed = float(a.time-start)+f*dt
            integral = integrated(f)
            if a.gas is not None:
                integral["stored"] = a.gas+f*(b.gas-a.gas)
            if target==22.1:
                t0,e0 = elapsed,integral
            delta = {k:v-e0[k] for k,v in integral.items()}
            yield dict(logn=target,step=a.step,fraction=f,seconds=elapsed-t0,**delta,
                       erg_s=power,center_Rsun=center,rms_Rsun=width,sha0=a.sha,sha1=b.sha)
            target = next(targets,None)
            if target is None:
                return
        energy = integrated(1.)
    raise ValueError("Missing upper bracket")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zones",type=Path)
    parser.add_argument("rates",type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--common",action="store_true",help="Use the coarse central sphere and include signed gas budgets")
    mode.add_argument("--mass",action="store_true",help="Track enclosed-mass bands at common central volume")
    args = parser.parse_args()
    zones,rates = args.zones,args.rates
    radius = read(zones/"101/zones.csv")[0]["r"] if args.common or args.mass else None
    rows = []
    for name,n in (("101",1),("137",2),("209",4)):
        groups = profiles(zones/name/"zones.csv",rates/name/"rates.csv",n,radius,args.mass)
        if args.mass:
            for (lo,hi,linear),history in groups.items():
                full = list(compare(history))[-1]
                half = list(compare(history,2))[-1]
                rows.append(dict(nz=name,lo_Msun=lo,hi_Msun=hi,linear=int(linear),
                                 seconds=full["seconds"],viscous=full["erg"],source=full["source"],
                                 compression=full["compression"],gravity_work=full["gravity_work"],
                                 stored=full["stored"],stride2_viscous=half["erg"]))
            continue
        samples = groups["all"]
        faces = samples[0].radii[::n]
        if n==1:
            common = faces
        if common!=faces:
            raise ValueError("Different physical volume")
        print(name,"max relative L1 discrepancy",max(s.error for s in samples),file=sys.stderr)
        for label,history in groups.items():
            band = dict(band=label,inner=history[0].radii[0],outer=history[0].radii[-1]) if args.common else {}
            for row,half in zip(compare(history),compare(history,2),strict=True):
                if label=="all" or row["logn"]==22.6:
                    rows.append(dict(nz=name,**band,**row,stride2_erg=half["erg"]))
    write_table(sys.stdout,rows)
