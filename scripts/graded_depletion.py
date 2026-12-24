"""Time H2 depletion in two identical radial bands on Runs 107 and 110."""
import json
from math import fsum, isfinite
from pathlib import Path
import sys

from cloud_prefix import clock_after, file_digest
from compare_cloud_forces import R_SUN
from compare_cloud_states import read as checkpoint, shell_volume
from graded_crossing import crossing, write
from graded_timestep import read
from refinement_cost import remaining, stamp


def abundance(state, band, n):
    """Hydrogen inventory proxy using Titan's X = Yp + 2 Yd convention."""
    cells = range((band-1)*n,band*n)
    r = state["r"]
    h = [state["rho"][k]*shell_volume(r[k],r[k+1])*
         (state["Y_nuc_1"][k]+2*state["Y_nuc_2"][k]) for k in cells]
    x = [state["x_chem_2"][k] for k in cells]
    if not all(0<w<float("inf") for w in h) or not all(0<=v<=1 for v in x):
        raise ValueError("Invalid shell")
    return fsum(w*v for w,v in zip(h,x))/fsum(h)


def sample(root,run,n,first,last,revision):
    if json.loads((root/"provenance.json").read_text())["git"]!=revision:
        raise ValueError("Unexpected solver")
    def window(name):
        rows = [row for row in read(root/(name+".csv"))
                if first<=int(float(row["step"]))<=last and row.get("accepted","true")=="true"]
        if [int(float(r["step"])) for r in rows]!=list(range(first,last+1)):
            raise ValueError("Incomplete "+name)
        return rows
    previous = None
    for s,d,p in zip(window("solver"),window("diagnostics"),window("step_errors"),strict=True):
        step,dt = int(s["step"]),float(s["dt_s"])
        path = root/"ck"/f"ck_{step:09d}.h5"
        digest = file_digest(path)
        _,clock,state = checkpoint(path,include_h2=False,precise=True)
        if (digest!=file_digest(path) or stamp(s,"time")!=clock or stamp(d,"time")!=clock
                or not dt==float(p["dt_s"])==float(d["dt_s"]) or dt<=0
                or float(s["error_estimate"])!=float(p["value"])):
            raise ValueError(f"Unmatched records at {step}")
        r = state["r"]
        if previous is None:
            start,grid = clock,r
        elif clock_after(previous,dt)!=clock or grid!=r:
            raise ValueError("Clock or grid changed")
        previous = clock
        shock = float(d["R_accretion_shock"])
        j = int(float(d["j_surface"]))
        if not isfinite(shock) or r[j]/R_SUN!=shock:
            raise ValueError(f"Unresolved shock marker at {step}")
        k = int(p["k"])
        h2 = p["family"]=="x" and p["component"]=="2"
        if h2 and state["x_chem_2"][k-1]!=float(p["after"]):
            raise ValueError("H2 limiter does not match checkpoint")
        yield dict(run=run,step=step,elapsed=remaining(start,clock),dt=dt,
                   r0=r[29*n],r1=r[30*n],r2=r[31*n],shock_face=j+1,shock=shock,
                   x30=abundance(state,30,n),x31=abundance(state,31,n),
                   mass=state["m"][31*n],family=p["family"],component=p["component"],k=k,
                   newton=s["newton"],transfers=s["h2_transfers"],wall=s["wall_s"],sha256=digest)


def compare(groups):
    radii = {(r["r0"],r["r1"],r["r2"]) for rows in groups for r in rows}
    if len(radii)!=1:
        raise ValueError("Radial boundaries differ")
    for rows in groups:
        for level in (0.1,0.05,0.025):
            a,b,t = crossing(rows,"x30",level)
            c,d,u = crossing(rows,"x31",level)
            if c["elapsed"]<=b["elapsed"]:
                raise ValueError("Overlapping passage brackets")
            work = [r for r in rows if b["step"]<r["step"]<=d["step"]]
            h2 = [r for r in work if r["family"]=="x" and int(r["component"])==2]
            yield dict(run=b["run"],level=level,first=b["step"],last=d["step"],
                       lower=c["elapsed"]-b["elapsed"],seconds=u-t,upper=d["elapsed"]-a["elapsed"],
                       steps=len(work),h2=len(h2),adjacent=sum(r["k"] in (r["shock_face"]-1,r["shock_face"]) for r in h2),
                       newton=sum(int(r["newton"]) for r in work),
                       transfers=sum(int(r["transfers"]) for r in work),
                       mass_gain=d["mass"]-b["mass"])


if __name__=="__main__":
    coarse,fine,out = map(Path,sys.argv[1:])
    groups = [list(sample(coarse,107,1,680,750,"c345dfc6dfb77613edfb78a377a5488ab1b81847")),
              list(sample(fine,110,2,719,872,"f441d875c83bb8623efc64991b166d2cfa9cf7f8"))]
    summary = list(compare(groups))
    out.mkdir()
    write(out/"passage.csv",summary)
    write(out/"samples.csv",groups[0]+groups[1])
