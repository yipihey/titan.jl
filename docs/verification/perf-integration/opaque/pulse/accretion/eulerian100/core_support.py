"""Compare pressure, self-gravity and Eulerian transport on stored states."""
from bisect import bisect_left
import csv
from itertools import groupby
import math
from pathlib import Path
import struct
import sys

from cold import energy_fraction
from compare import rows
from force_window import saved_frames
from graded_force_rate import flux, inflow
from profiles import checkpoint, RSUN


def limited(r,u,rho,j):
    """Same inward-flow stencil as inflow, with upstream 82ab0736's kinetic cap."""
    def zone(i):
        lo,hi = (flux(r,u,rho,k) for k in (i,i+1))
        if lo>0 or hi>=0:
            raise ValueError("expected central inflow")
        flow = (lo+hi)/2
        du,dv = u[i+1]-u[i],u[i+2]-u[i+1]
        fraction = energy_fraction(du/(r[i+1]-r[i]),dv/(r[i+2]-r[i+1]),
                                   abs(flow)*du**2,(hi*dv**2-lo*du**2)/8)
        return flow*(u[i+1]-fraction*du)
    return zone(j-1)-zone(j)


def f32(x):
    return struct.unpack("<f",struct.pack("<f",x))[0]


def duration(stream,step,end):
    data = [(int(r["step"]),float(r["dt_s"])) for r in stream if step<int(r["step"])<=end]
    if (not data or [k for k,_ in data]!=list(range(step+1,end+1)) or
            not all(math.isfinite(dt) and dt>0 for _,dt in data)):
        raise ValueError("invalid interval")
    return math.fsum(dt for _,dt in data)


def evaluate(root,step,nz,profile):
    _,(r,u,rho) = checkpoint(root,step,nz,("r","u","rho"))
    if len(profile)!=nz-1 or len(rho)!=nz or r[0]!=0 or u[0]!=0:
        raise ValueError("invalid snapshot")
    end = step+(1 if nz==209 else 25)
    dt = duration(rows(root/("solver.csv" if nz==209 else "steps_eulerian.csv")),step,end)
    _,(r_end,u_end) = checkpoint(root,end,nz,("r","u"))
    if r_end!=r or len(u_end)!=len(u):
        raise ValueError("need identical fixed faces")
    if nz==209:
        _,_,frame = next(saved_frames(root,step,step))
    for j,row in enumerate(profile,1):
        if (row["shell"]!=j or row["rho"]!=rho[j-1] or row["u"]!=u[j] or
                row["r_Rsun"]!=r[j]/RSUN):
            raise ValueError("misaligned EOS and state")
        if nz==209 and f32(row["a_gas"]+row["a_turb"])!=frame["mom_pressure"][j-1]:
            raise ValueError("pressure reconstruction mismatch")
    for aperture in (.01,.05,.1,.3,.5):
        outer = bisect_left(r,aperture*RSUN)
        for j in (outer-1,outer):
            if not 1<=j<nz-1:
                raise ValueError("invalid face")
            row = profile[j-1]
            mass = 2*math.pi/3*sum(rho[k]*(r[k+1]**3-r[k]**3) for k in (j-1,j))
            mdot,pdot = inflow(r,u,rho,j)
            if nz==209 and f32(pdot/mass)!=frame["mom_advection"][j-1]:
                raise ValueError("momentum reconstruction mismatch")
            gravity = row["g_self"]
            surplus = row["a_gas"]+row["a_turb"]-gravity
            transport = (pdot-u[j]*mdot)/mass
            capped = (limited(r,u,rho,j)-u[j]*mdot)/mass
            yield (nz,step,aperture,j,r[j]/RSUN,u[j],gravity,row["support"],
                   row["a_turb"]/gravity,surplus,transport,capped,
                   surplus+transport,surplus+capped,end,dt,u_end[j],(u_end[j]-u[j])/dt)


if __name__=="__main__":
    raw,fresh,archive,parent = map(Path,sys.argv[1:])
    expected = [(100,175,fresh),(100,225,archive),*((209,i,parent) for i in (601,602,636,637))]
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("nz step aperture_Rsun shell r_Rsun u g_self support turbulent_share surplus harmonic limited subtotal_harmonic subtotal_limited end_step elapsed_s end_u mean_du_dt".split())
    for (n,s,p),(key,group) in zip(expected,groupby(rows(raw),lambda r:(int(r["nz"]),int(r["step"]))),strict=True):
        if key!=(n,s):
            raise ValueError("unexpected checkpoint")
        data = [{k:float(v) for k,v in r.items()} for r in group]
        for record in evaluate(p,s,n,data):
            writer.writerow([f"{x:.10g}" for x in record])
