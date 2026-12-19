"""Measure artificial viscosity at fixed spherical Eulerian endpoints.

Usage: cloud_viscosity.py RUN VERIFIED_PREFIX VISCOSITY_REPLAY [--include-initial]
Combine the work in momentum rows with the heat in energy rows. Independently
reconstruct the stress from velocity divided by radius. No stage quadrature.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import sys
import tomllib

from cloud_boundary_work import records
from cloud_prefix import pinned_provenance


def tensor_stress(h,inner,r,speed,u,rho,cs):
    """Spherical tensor stress and heat for shells with a free momentum row."""
    # At the regular centre the two u/r limits coincide.
    rc,dr = (r+inner)/2,r-inner
    strain = rc*(u/r-speed/inner)/dr if inner else 0.
    divergence = 3*(r*r*u-inner*inner*speed)/(r**3-inner**3)
    length = h["av_zone"]*dr
    rate = min(0.,divergence) if strain<0 else 0.
    stress = -h["cqvis"]*rho*length*(h["cq1"]*cs-h["cq2"]*length*rate)*strain
    heat = -4*math.pi*rc**2*dr*strain*stress
    return stress,heat


def check_shells(rows,h):
    """Return the worst absolute stress and heat discrepancies in units of their peaks."""
    inner = speed = 0.
    stress_err = heat_err = 0.
    for i,s in enumerate(rows,1):
        r,u = s["r"],s["u"]
        if (s["zone"]!=i or not all(map(math.isfinite,s.values())) or
                r<=inner or min(s["rho"],s["mass"],s["cs"])<=0):
            raise ValueError(f"Invalid input at zone {i}")
        stress,heat = tensor_stress(h,inner,r,speed,u,s["rho"],s["cs"])
        if i==len(rows):
            rc = (r+inner)/2
            # Prescribed inflow uses actual boundary area in the last
            # shell's work instead of the interior tensor lever arm.
            heat -= 4*math.pi*stress*(r**2-rc**3/r)*u
            if s["work"]!=0:
                raise ValueError("No momentum row at outer boundary")
        elif s["power"]!=0:
            raise ValueError("Unexpected interior boundary work")
        if i==1 and (s["heat"]!=0 or s["stress"]!=0):
            raise ValueError("Nonzero viscous heating or stress at regular centre")
        stress_err = max(stress_err,abs(stress-s["stress"]))
        heat_err = max(heat_err,abs(heat-s["heat"]))
        inner,speed = r,u
    def normalized(error,key):
        peak = max(abs(s[key]) for s in rows)
        return error/peak if peak else (0. if error==0 else math.inf)
    return normalized(stress_err,"stress"),normalized(heat_err,"heat")


def summary(rows,diag,h):
    step = int(diag["step"])
    if (len(rows)!=int(diag["nz"]) or any(s["step"]!=step for s in rows)
            or step!=diag["step"]):
        raise ValueError("Unmatched frame")
    stress_err,heat_err = check_shells(rows,h)
    heat = [s["heat"] for s in rows]
    power = rows[-1]["power"]
    total = math.fsum(heat)
    work = math.fsum(s["work"] for s in rows)
    # Internal kinetic work + heat equals power entering from outside.
    gap = math.fsum([*heat,*(s["work"] for s in rows),-power])
    scale = math.fsum(abs(s[k]) for s in rows for k in ("heat","work","power"))
    core = int(diag["j_hydrostatic"])-1
    edge = int(diag["j_surface"])-1 if diag["has_protostar"] else None
    if not 0<=core<len(rows) or (edge is not None and not 0<edge<len(rows)):
        raise ValueError("Invalid face selection")
    out = dict(step=step,heat=total,work=work,boundary_in=power,
               relative_gap=abs(gap)/scale if scale else 0.,
               stress_error=stress_err,heat_error=heat_err,
               min_heat=min(heat),core=core,edge=edge)
    # Never treat cooling as zero when computing a normalized heating profile.
    valid = min(heat)>=0 and total>0
    peak = heat.index(max(heat)) if valid else None
    def inside(k):
        return math.fsum(heat[:k])/total if valid and k is not None else None
    return dict(**out,peak=peak+1 if valid else None,peak_share=max(heat)/total if valid else None,
                effective_shells=1/math.fsum((x/total)**2 for x in heat) if valid else None,
                core_share=inside(core),surface_share=inside(edge))


def audit(root,prefix,replay,*,include_initial=False):
    diag = [dict((k,float(r[k])) for k in
                 ("step","nz","j_hydrostatic","j_surface","has_protostar"))
            for r in records(prefix/"diagnostics.csv")]
    if not diag or diag[0]["step"]<0 or not diag[0]["step"].is_integer():
        raise ValueError("Expected a valid initial frame")
    start = int(diag[0]["step"])
    if any(r["step"]!=start+i for i,r in enumerate(diag)):
        raise ValueError("Missing or unordered diagnostics")
    steps = range(start+int(not include_initial),start+len(diag))
    if not steps:
        raise ValueError("No frames to check")
    pinned_provenance(root,prefix/"prefix.sha256",steps)
    with (root/"config.toml").open("rb") as source:
        h = tomllib.load(source)["hydro"]
    shells = records(replay/"shells.csv")
    groups = groupby(shells,lambda row:int(row["step"]))
    for step,(k,chunk),origin in zip(steps,groups,records(replay/"origin.csv"),strict=True):
        if step!=k:
            raise ValueError("Missing or unordered endpoints")
        rows = [{name:float(x) for name,x in row.items()} for row in chunk]
        c = {key:float(x) for key,x in origin.items()}
        if (not rows or c["step"]!=step or not all(map(math.isfinite,c.values())) or
                c["r"]!=0 or c["mass_flux"]!=0 or c["first_mass"]!=rows[0]["mass"] or
                c["first_cs"]!=rows[0]["cs"] or c["stress"]!=rows[0]["stress"] or
                c["heat"]!=rows[0]["heat"]):
            raise ValueError("Inconsistent central boundary")
        yield dict(**summary(rows,diag[k-start],h),origin_mach=c["u"]/c["first_cs"],
                   origin_mass_fraction=c["m"]/c["first_mass"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("root","prefix","replay"):
        parser.add_argument(key,type=Path)
    parser.add_argument("--include-initial",action="store_true",
                        help="Include the first saved state of a run or branch")
    for i,row in enumerate(audit(**vars(parser.parse_args()))):
        if not i:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
