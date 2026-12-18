"""Mechanical powers on the two ABN02 formation grids, positive into gas."""
import argparse
from itertools import groupby, pairwise
from math import fsum, pi
from pathlib import Path
import tomllib
from typing import NamedTuple

from check_cloud_surface import rows
from check_formation_transport import central_mean, closure, profiles
from check_ir_mass import face_density
from cloud_centre import M_SUN
from cloud_chemistry import M_H
from cloud_common_time import time
from compare_cloud_forces import R_SUN
from compare_cloud_states import shell_volume
from compare_projection_window import save
from force_window import G


class Face(NamedTuple):
    rate: float
    dual: float
    gravity: float
    correction: float
    scale: float
    transport: float
    potential: float


def kinetic_flux(velocities,i,rate):
    """Signed donor kinetic energy flux in excess of the midpoint kinetic energy."""
    if i==0:
        return 0.
    donor=i-1 if rate>=0 else i
    return rate*(velocities[donor+1]-velocities[donor])**2/8


def gravity_work(cells,halo,count,stride=1,*,reconstruct=face_density):
    """Keep nodal masses and speeds at common faces when grouping fine cells."""
    if (count+2)*stride>len(cells):
        raise ValueError("Missing donor stencil")
    edges=list(cells.values())[stride-1::stride]
    r=[0.]+[c["radius_cm"] for c in edges]
    u=[0.]+[c["u_cm_s"] for c in edges]
    m=[0.]+[c["mass_sun"]*M_SUN for c in edges]
    full=[0.]+[c["radius_cm"] for c in cells.values()]
    masses=[c["rho"]*shell_volume(full[i-1],full[i]) for i,c in cells.items()]
    dm=[fsum(masses[i:i+stride]) for i in range(0,len(masses),stride)]
    d=[c["rho"] for c in edges] if stride==1 else [
        mass/shell_volume(a,b) for mass,(a,b) in zip(dm,pairwise(r),strict=True)]
    centres=[(a+b)/2 for a,b in pairwise(r)]
    if r[count+1]>halo["r_tab"][0]:
        raise ValueError("Halo is no longer uniform")
    h=halo["rho_tab"][0]
    carry=carry_scale=carry_mass=carry_jump=0.
    for k in range(1,count+1):
        lo,x,hi=r[k-1:k+2]
        dual=(dm[k-1]+dm[k])/2
        rate=4*pi*x*x*u[k]*reconstruct(d,centres,r,u[k],k)
        gravity=G*(m[k]+4*pi/3*h*x**3)/(x*x)
        # Difference the halo potential analytically to remove the additive constant.
        left=G*m[k-1]/lo if lo else 0.
        right=G*m[k+1]/hi
        jump=(left-right)/2+G*dual/x+pi*G*h*(hi**2-lo**2)/3
        force=-dual*u[k]*gravity
        binding=-rate*jump
        gap=binding-force
        # Insert the power for the measured mass flux in a uniform
        # field across the two shell centres. This split also works at u=0.
        reference=-rate*gravity*((hi-lo)/2)
        transport=reference-force
        potential=binding-reference
        # Bound roundoff against the absolute terms, including the original
        # halo offset and the conversion from saved masses in solar units.
        scale=abs(force)+abs(rate)*(left+right+G*dual/x+abs(halo["phi_tab"][0]))
        share=dm[k-1]/(2*dual)
        correction=carry+share*gap
        yield Face(rate,dual,gravity,correction,carry_scale+share*scale,
                   carry_mass+share*transport,carry_jump+share*potential)
        carry=gap-share*gap
        carry_scale=(1-share)*scale
        carry_mass=transport-share*transport
        carry_jump=potential-share*potential


def powers(cells,halo,count,native=None):
    if native is not None and len(native)!=count:
        raise ValueError("Incomplete energy replay")
    u=[0.]+[c["u_cm_s"] for c in cells.values()]
    prev=low=0.
    for k,face in enumerate(gravity_work(cells,halo,count),1):
        rate,correction=face.rate,face.correction
        c=cells[k]
        x=c["radius_cm"]
        if face.dual!=c["dual_g"]:
            raise ValueError("Dual mass mismatch")
        closure([rate,prev,-2*c["flux"]],abs(rate)+abs(prev))
        closure([face.gravity,c["gravity"]],face.gravity)
        closure([correction,-face.transport,-face.potential],face.scale)
        kinetic=c["flux"]*(u[k]-u[k-1])*((u[k]+u[k-1])/2-c["velocity"])
        sweep=kinetic_flux(u,k-1,prev)-kinetic_flux(u,k,rate)
        high=4*pi*x*x*u[k]
        pressure=c["gas"]*(low-high)
        if native is not None:
            q=native[k-1]
            if (q["step"],q["shell"],q["visc"])!=(c["step"],k,c["heat"]):
                raise ValueError("Mismatched native shell")
            closure([correction,-q["gravity"]],face.scale)
            closure([kinetic,sweep,-q["kin_adv"]],abs(kinetic)+abs(sweep))
            closure([pressure,-q["pressure"]],c["gas"]*(abs(low)+abs(high)))
        yield dict(pressure=pressure,visc=c["heat"],gravity=correction,
                   transport=face.transport,potential=face.potential,
                   kinetic=kinetic,redistribution=sweep,combined=correction+c["heat"]+kinetic+sweep)
        prev,low=rate,high


def history(root,n,native):
    halo=tomllib.loads((root/f"cloud{n}/boundary.toml").read_text())["ext_halo"]
    config=tomllib.loads((root/f"cloud{n}/config.toml").read_text())
    if not (config["hydro"]["compatible_gravity_work"] and config["hydro"]["gravity"]=="newtonian"
            and config["mesh"]["mode"]=="eulerian" and config["mesh"]["regular_centre"]):
        raise ValueError("Expected fixed grid with compatible gravity")
    tables={}
    if native:
        for step,group in groupby(rows(native/f"native{n}/powers.csv"),lambda q:q["step"]):
            if step in tables:
                raise ValueError("Repeated native step")
            tables[step]=list(group)
    stride={101:1,137:2}[n]
    count=34*stride
    data=[]
    for x,cells in profiles(root,root/"onset.csv",n):
        step=int(x["step"])
        samples=list(powers(cells,halo,count,tables.pop(step) if native else None))
        # Sum extensive powers over the identical spherical volumes.
        block=[]
        for i in range(0,count,stride):
            pair=samples[i:i+stride]
            block.append({key:fsum(q[key] for q in pair) for key in pair[0]})
        if stride==2:
            for row,face in zip(block,gravity_work(cells,halo,34,stride),strict=True):
                row["projected"]=face.correction
        grid=[cells[i]["radius_cm"] for i in range(stride,count+1,stride)]
        if data and (grid!=radii or step!=data[-1]["step"]+1 or time(x)<=data[-1]["time"]
                     or central_mean(cells)<=data[-1]["rho"]):
            raise ValueError("Changed mesh or unordered history")
        radii=grid
        data.append(dict(step=step,time=time(x),rho=central_mean(cells),shells=block))
    if tables:
        raise ValueError("Unmatched native steps")
    if not data:
        raise ValueError("No formation samples")
    return radii,data


def weights(data,lo,hi):
    """Integrate between density crossings in physical time, clipping both end steps."""
    if not data[1]["rho"]<=lo<hi<=data[-2]["rho"]:
        raise ValueError("Need an extra sample on either side of the density interval")
    for i,(a,b) in enumerate(pairwise(data)):
        start,end=max(a["rho"],lo),min(b["rho"],hi)
        if start>=end:
            continue
        d=b["rho"]-a["rho"]
        x,y=(start-a["rho"])/d,(end-a["rho"])/d
        dt=float(b["time"]-a["time"])
        # Means of t and t(t-1) over [x,y] for t in units of this step.
        yield i,dt*(y-x),(x+y)/2,(x*x+x*y+y*y)/3-(x+y)/2


def integrate(data,parts,values):
    """Trapezoids and two sensitivity checks with the previous or next sample."""
    result=[]
    for i,seconds,mid,curvature in parts:
        a,b=values[i:i+2]
        dt=float(data[i+1]["time"]-data[i]["time"])
        t0=float(data[i-1]["time"]-data[i]["time"])/dt
        t1=float(data[i+2]["time"]-data[i]["time"])/dt
        def extra(t,v):
            return seconds*curvature*((v-a)-t*(b-a))/(t*(t-1))
        result.append((seconds*(a+mid*(b-a)),extra(t0,values[i-1]),extra(t1,values[i+2])))
    return tuple(map(fsum,zip(*result)))


def measure(radii,data,n,lo,hi):
    parts=list(weights(data,lo,hi))
    common=dict(nz=n,lo=lo,hi=hi,first=data[parts[0][0]]["step"],
                last=data[parts[-1][0]+1]["step"],seconds=fsum(p[1] for p in parts))
    keys=data[0]["shells"][0].keys()
    shells=[]
    for j,r in enumerate(radii):
        record=dict(**common,shell=j+1,r_Rsun=r/R_SUN)
        for key in keys:
            values=[x["shells"][j][key] for x in data]
            record[key]=integrate(data,parts,values)[0]
        record.setdefault("projected",None)
        shells.append(record)
    totals=[]
    for key in keys:
        values=[fsum(s[key] for s in x["shells"]) for x in data]
        work,left,right=integrate(data,parts,values)
        closure([work,-fsum(s[key] for s in shells)],fsum(abs(s[key]) for s in shells))
        totals.append(dict(**common,term=key,erg=work,previous_delta=left,next_delta=right))
    return shells,totals


def compare(root,out,native=None):
    a,x=history(root,101,native)
    b,y=history(root,137,native)
    if a!=b:
        raise ValueError("Unequal radial coverage")
    for name in ("config.toml","boundary.toml"):
        if (root/"cloud101"/name).read_bytes()!=(root/"cloud137"/name).read_bytes():
            raise ValueError("Different inputs")
    X=tomllib.loads((root/"cloud101/config.toml").read_text())["microphysics"]["x_primordial"]
    shells,totals=[],[]
    for lo,hi in pairwise((1e20*M_H/X,1e21*M_H/X,1e-2)):
        for n,data in ((101,x),(137,y)):
            local,full=measure(a,data,n,lo,hi)
            shells.extend(local)
            totals.extend(full)
    out.mkdir()
    save(out/"shells.csv",shells)
    save(out/"work.csv",totals)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--native",type=Path,help="Also compare with Julia energy rows")
    compare(**vars(parser.parse_args()))
