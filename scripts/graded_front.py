"""Track the steepest outward H₂ jump and audit fixed-time TR-BDF2 replays."""
import csv
from itertools import groupby
from math import fsum, isfinite, log1p
from pathlib import Path
import sys

from central_h2_budget import tracer_change
from collapse_clock import curvature
from graded_ledger import read as numeric
from graded_surface import candidate
from graded_timestep import read
from refinement_cost import interval, stamp


def track(folder, peaks):
    accepted = [r for r in read(peaks) if r["accepted"]=="true"]
    errors = {int(r["step"]):r for r in accepted}
    if not errors or len(errors)!=len(accepted):
        raise ValueError("Missing or repeated accepted estimates")
    expected = list(range(min(errors),max(errors)+1))
    groups = groupby(numeric(folder/"zones.csv"),key=lambda r:int(r["step"]))
    states = ((i,list(g)) for i,g in groups if i in errors)
    for step,(i,z) in zip(expected,states,strict=True):
        if i!=step or [r["k"] for r in z]!=list(range(1,len(z)+1)):
            raise ValueError("Missing or unordered profiles")
        p = errors[step]
        k = int(p["k"])
        field = {("T","0"):"T",("x","2"):"xH2",("x","1"):"xHp",
                 ("x","3"):"xHep",("x","6"):"xHD",("rho","0"):"rho",
                 ("u","0"):"u",("w","0"):"w"}[p["family"],p["component"]]
        if field in ("u","w"):
            k -= 1  # Record the shell ending at this Julia face.
        if not 1<=k<=len(z) or z[k-1][field]!=float(p["after"]):
            raise ValueError("Peak and profile disagree")
        # Interface j is the OUTER face of shell j (Julia face j+1).
        j = max(range(1,len(z)),key=lambda q:z[q]["xH2"]-z[q-1]["xH2"])
        a,b = z[j-1:j+1]
        cross = candidate(z)
        yield dict(step=step,dt=float(p["dt_s"]),peak=field,shell=k,jump_face=j,
                   sonic_face=cross["sonic"]-1 if cross["sonic"] else None,
                   r_solar=a["r"],u_cm_s=a["u"],T_in=a["T"],T_out=b["T"],
                   x_in=a["xH2"],x_out=b["xH2"],jump=b["xH2"]-a["xH2"])


def budgets(folder, levels=3):
    work = read(folder/"substeps.csv")
    start,end = stamp(work[0],"from"),stamp(work[0],"time")
    dt = float(work[0]["dt_used"])
    data = numeric(folder/"front.csv")
    shells = sorted({r["k"] for r in data})
    if not 3 <= levels < sys.maxsize.bit_length()+1:
        raise ValueError("Expected at least three representable refinement levels")
    count = (1 << levels)-1
    if not shells or len(data)!=count*len(shells) or len(work)!=count:
        raise ValueError("Expected one accepted step per bin and shell")
    initial = {}
    for level in range(levels):
        n = 1 << level
        rows = [r for r in work if int(r["bins"])==n]
        if [int(r["bin"]) for r in rows]!=list(range(1,n+1)):
            raise ValueError("Expected exactly one step per refinement bin")
        interval(rows,start[0],end[0],n,tails=(start[1],end[1]),free_dt=dt)
        for k in shells:
            terms = [r for r in data if r["bins"]==n and r["k"]==k]
            for a,b in zip(terms,rows,strict=True):
                if (a["step"]!=int(work[0]["step"]) or a["bin"]!=int(b["bin"]) or
                        a["dt"]!=float(b["dt_used"]) or not all(map(isfinite,a.values()))):
                    raise ValueError("Budget and substep disagree")
            for a,b in zip(terms,terms[1:]):
                if a["final_g"]!=b["initial_g"] or a["final_x"]!=b["initial_x"]:
                    raise ValueError("Discontinuous shell history")
            first,last = terms[0],terms[-1]
            sums = (fsum(r[key] for r in terms) for key in ("dm_g","adv_g","mix_g","chem_g"))
            start_state = first["initial_g"],first["initial_x"]
            if initial.setdefault(k,start_state)!=start_state:
                raise ValueError("Mismatched starting state")
            change = tracer_change(first["initial_g"],first["initial_x"],
                                   last["final_g"],last["final_x"],*sums)
            inferred = fsum((change["delta_x"],-change["advection_x"],-change["mixing_x"]))
            yield dict(step=int(first["step"]),bins=n,k=int(k),T=last["final_T"],
                       outer_u=last["outer_u"],x=last["final_x"],inferred_x=inferred,**change)


def compare(folder, peaks, levels=3):
    """Compare the controlling H₂ curvature with local endpoint differences."""
    work = read(folder/"substeps.csv")
    step = work[0]["step"]
    peak, = (p for p in read(peaks) if p["step"]==step and p["accepted"]=="true")
    if (peak["family"],peak["component"])!=("x","2"):
        raise ValueError("Expected H₂ control")
    k = int(peak["k"])
    states = {r["bins"]:r for r in budgets(folder, levels) if r["k"]==k}
    if (float(peak["dt_s"])!=float(work[0]["dt_used"]) or
            float(peak["value"])!=float(work[0]["err_est"]) or
            float(peak["after"])!=states[1]["x"]):
        raise ValueError("Original step and replay disagree")
    for level in range(levels-1):
        n = 1 << level
        a,b = states[n],states[2*n]
        delta = b["x"]-a["x"]
        change = log1p(delta/(a["x"]+float(peak["scale"])))
        yield dict(step=int(step),k=k,bins=n,refined_bins=2*n,original_curvature=curvature(peak),
                   delta_x=delta,weighted_log_difference=abs(change)*float(peak["weight"])/float(peak["rtol"]),
                   delta_T=b["T"]-a["T"],delta_u=b["outer_u"]-a["outer_u"])


if __name__=="__main__":
    if sys.argv[1:2]==["--compare"]:
        rows = list(compare(*map(Path,sys.argv[2:])))
    else:
        args = list(map(Path,sys.argv[1:]))
        rows = list(budgets(*args) if len(args)==1 else track(*args))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
