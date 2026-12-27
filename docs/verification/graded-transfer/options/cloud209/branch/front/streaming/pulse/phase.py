"""Follow H2 loss and group 2 pulses relative to changes of the reported shock face."""
from collections import defaultdict
from math import fsum, isfinite, log10, pi
from struct import pack
from pathlib import Path
import sys

from cloud_prefix import check_estimates, valid_advance
from compare_cloud_states import read as checkpoint
from force_window import saved_frames
from graded_crossing import crossing, write
from graded_timestep import read

TFF = 35983529874075.22  # s, common initial central free-fall time
SHELLS = (125,162,169)


def records(root, first, last):
    def table(name):
        data = [r for r in read(root/name) if first<=float(r["step"])<=last]
        if [float(r["step"]) for r in data]!=list(range(first,last+1)):
            raise ValueError("Missing or unordered step")
        return data
    checks = defaultdict(list)
    for r in read(root/"step_errors.csv"):
        if first<=int(r["step"])<=last:
            checks[int(r["step"])].append(r)
    previous = None
    for (step,t,p),s,a in zip(saved_frames(root,first,last),table("solver.csv"),
                              table("diagnostics.csv"),strict=True):
        clock = float(s["time_s"]),float(s["time_lo_s"])
        dt = float(s["dt_s"])
        if (s["mode"]!="trbdf2" or clock!=(t,float(a["time_lo_s"])) or
            t!=float(a["time_s"]) or dt!=float(a["dt_s"]) or
            previous and not valid_advance(previous,clock,dt)):
            raise ValueError("Step clock mismatch")
        if not previous:
            start,grid = clock,p["logr_o"]
        previous = clock
        check_estimates(checks[step],s)
        peak = checks[step][-1]
        radius = float(a["R_accretion_shock"])
        k = int(float(a["j_surface"]))
        if not (0<k<len(grid) and grid==p["logr_o"] and
                pack("<f",log10(radius))==pack("<f",grid[k-1])):
            raise ValueError("Unexpected shock or mesh")
        yield dict(step=step,clock=clock,elapsed=fsum((*clock,-start[0],-start[1])),k=k,r=radius,
                   x=p["xH2"],light={j:p["L_2"][j-1] for j in SHELLS},
                   dt=dt,wall=float(s["wall_s"]),transfers=int(s["h2_transfers"]),
                   family=(peak["family"],peak["component"]),zone=int(peak["k"]))


def cycles(rows):
    edges = [i for i in range(1,len(rows)) if rows[i]["k"]!=rows[i-1]["k"]]
    for i in edges:
        if rows[i]["k"]!=rows[i-1]["k"]+1:
            raise ValueError("Expected one outward face change")
    for a,b in zip(edges,edges[1:]):
        first,last = rows[a],rows[b]
        k = first["k"]+1
        span = [dict(r,h2=r["x"][k-1]) for r in rows[a:b+1]]
        work = span[1:]
        dt = last["elapsed"]-first["elapsed"]
        peak = {}
        for j in SHELLS:
            if not all(isfinite(r["light"][j]) for r in span):
                raise ValueError("Invalid luminosity")
            high = max(span,key=lambda r:r["light"][j])
            peak[f"L{j}"] = high["light"][j]
            peak[f"step{j}"] = high["step"]
            peak[f"phase{j}"] = (high["elapsed"]-first["elapsed"])/dt
        for level,name in [(0.05,"phase_x005"),(0.005,"phase_x0005")]:
            _,_,event = crossing(span,"h2",level)
            peak[name] = (event-first["elapsed"])/dt
        chem = [r for r in work if r["family"]==("x","2")]
        opt = [r for r in work if r["family"]==("E","2")]
        yield dict(first=first["step"],last=last["step"],shell=k,r0=first["r"],r1=last["r"],
                   seconds=dt,lower=dt-last["dt"],upper=dt+first["dt"],tff_fraction=dt/TFF,
                   steps=len(work),wall=fsum(r["wall"] for r in work),
                   transfers=sum(r["transfers"] for r in work),h2_steps=len(chem),
                   h2_local=sum(r["zone"]==k for r in chem),optical_steps=len(opt),
                   optical_outer=sum(162<=r["zone"]<=169 for r in opt),
                   optical_wall=fsum(r["wall"] for r in opt),
                   optical_transfers=sum(r["transfers"] for r in opt),
                   optical_seconds=fsum(r["dt"] for r in opt),**peak)


def maxima(rows, intervals):
    """Retain every strict sampled maximum, without filtering on amplitude."""
    for c in intervals:
        span = [r for r in rows if c["first"]<=r["step"]<=c["last"]]
        for j in SHELLS:
            for a,r,b in zip(span,span[1:],span[2:]):
                if a["light"][j]<r["light"][j]>b["light"][j]:
                    elapsed = r["elapsed"]-span[0]["elapsed"]
                    yield dict(shell=c["shell"],observer=j,step=r["step"],seconds=elapsed,
                               phase=elapsed/c["seconds"],L=r["light"][j],
                               xH2=r["x"][c["shell"]-1],before_s=r["dt"],after_s=b["dt"])


def verify(root,rows,peaks):
    """Check every reported local peak against the archived state at full precision."""
    stamps = {r["step"]:r["clock"] for r in rows}
    for r in peaks:
        step = r["step"]
        path = root/"ck"/f"ck_{step:09d}.h5"
        _,clock,s = checkpoint(path,precise=True,include_h2=False)
        j = r["observer"]
        power = fsum(4*pi*s["r"][i]**2*s["F_2"][i] for i in (j-1,j))/2/3.828e33
        x = s["x_chem_2"][r["shell"]-1]
        if clock!=stamps[step] or pack("<ff",power,x)!=pack("<ff",r["L"],r["xH2"]):
            raise ValueError(f"Peak differs from checkpoint at step {step}")


if __name__=="__main__":
    root,dest = map(Path,sys.argv[1:])
    rows = list(records(root,3150,3860))
    intervals = list(cycles(rows))
    peaks = list(maxima(rows,intervals))
    verify(root,rows,peaks)
    write(dest/"phase.csv",intervals)
    write(dest/"maxima.csv",peaks)
