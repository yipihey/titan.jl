"""Measure radial support over the contiguous Mach < 0.1 core at two events."""
from math import fsum, isfinite, pi
from pathlib import Path
from itertools import groupby
import sys

from density import ledger, read, remaining, write, checkpoint_config


def audit(rows,fine,formation,shock):
    event,label = rows[0]["event"],rows[0]["label"]
    step = int(rows[0]["step"])
    core = int(rows[0]["core"])
    def path(i):
        if label=="reference":
            return fine/"ck"/f"ck_{i:09d}.h5"
        folder = formation if event=="flag" else shock
        return folder/f"step-{i}.h5"
    records = [read(path(i),precise=True) for i in range(step-1,step+2)]
    cfg,t,s = records[1]
    if any(checkpoint_config(raw)!=checkpoint_config(cfg) or state["r"]!=s["r"]
           for raw,_,state in records):
        raise ValueError("Grid or configuration changed")
    if len(rows)!=len(s["rho"])-1 or core<2:
        raise ValueError("Missing interior faces or core")
    h,k = remaining(records[0][1],t),remaining(t,records[2][1])
    if min(h,k)<=0:
        raise ValueError("Expected increasing accepted times")
    def deriv(a,b,c):
        return (k*(b-a)/h + h*(c-b)/k)/(h+k)
    def mass(state,i):
        return fsum(2*pi/3*(s["r"][j+1]**3-s["r"][j]**3)*state["rho"][j]
                    for j in (i-1,i))
    terms = ("gravity","pressure","radiation","viscosity","advection")
    data = []
    for i,r in enumerate(rows,1):
        if int(r["j"])!=i+1 or float(r["u"])!=s["u"][i] or int(r["step"])!=step:
            raise ValueError("Force and checkpoint alignment failed")
        if i+1>core:
            continue
        m = [mass(state,i) for _,_,state in records]
        u = [state["u"][i] for _,_,state in records]
        f = {key:float(r[key]) for key in (*terms,"net")}
        f["support"] = f["pressure"]+f["radiation"]
        f["imbalance"] = abs(f["support"]+f["gravity"])
        f["assembly_error"] = abs(fsum(f[key] for key in terms)-f["net"])
        f["du_dt"] = deriv(*u)
        f["mass_term"] = u[1]*deriv(*m)/m[1]
        dp = deriv(*(a*b for a,b in zip(m,u)))/m[1]
        f["momentum_error"] = abs(dp-f["net"])
        if not all(isfinite(x) for x in f.values()) or not m[1]>0 or f["gravity"]>=0:
            raise ValueError("Invalid core sample")
        data.append((m[1],f))
    norm = fsum(-m*f["gravity"] for m,f in data)
    totals = {key:fsum(m*f[key] for m,f in data)/norm for key in data[0][1]}
    return dict(event=event,label=label,step=step,core_face=core,dt_before=h,dt_after=k,
                inward_faces=sum(float(r["u"])<0 for r in rows[:core-1]),
                slowing_infall=sum(float(r["u"])<0 and f["du_dt"]>0 for r,(_,f) in zip(rows,data)),
                **totals)


if __name__=="__main__":
    out,table,*paths = map(Path,sys.argv[1:])
    groups = groupby(ledger(table),key=lambda r:(r["event"],r["label"]))
    result = [audit(list(rows),*paths) for _,rows in groups]
    if len(result)!=4 or {(r["event"],r["label"]) for r in result} != {
            (event,label) for event in ("flag","shock") for label in ("reference","trial")}:
        raise ValueError("Expected four samples")
    write(out,result)
