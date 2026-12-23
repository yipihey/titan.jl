"""Compare elapsed cost and fixed-radius mass growth over contiguous worker windows."""
import csv
from fractions import Fraction
from math import fsum, isfinite, isnan
from pathlib import Path
import sys
import tomllib

from cloud_prefix import file_digest, history
from compare_cloud_forces import R_SUN
from compare_cloud_states import read
from graded_crossing import write
from graded_front_frame import M_SUN

YEAR = 3.15576e7
WINDOWS = ((107,137,927,963),(108,209,565,593),(109,101,1181,1280))


def clock(row):
    return Fraction(float(row["time_s"]))+Fraction(float(row["time_lo_s"]))


def check_closure(stages,tol):
    values = [float(r[key]) for r in stages for key in ("thermal","relative")]
    if not (isfinite(tol) and tol>0 and values and all(0<=x<=tol for x in values)):
        raise ValueError("Unclosed H2 stage")
    return max(values)


def measure(root,run,nz,first,last):
    with (root/"config.toml").open("rb") as f:
        tol = tomllib.load(f)["solver"]["h2_coupling_tol"]
    with (root/"solver.csv").open() as f:
        start = int(next(csv.DictReader(f))["step"])
    _,steps = history(root/"solver.csv",((i,None) for i in range(start,last+1)))
    _,diag = history(root/"diagnostics.csv",((i,None) for i in range(start-1,last+1)))
    _,stages = history(root/"h2_stages.csv",((i,s) for i in range(start,last+1)
                                             for s in ("midpoint","endpoint")))
    steps = steps[first-start:]
    diag = diag[first-start:]
    stages = stages[2*(first-start):]
    if len(steps)!=last-first+1 or len(diag)!=len(steps)+1:
        raise ValueError("Incomplete window")
    with (root/"step_errors.csv").open() as f:
        errors = [e for e in csv.DictReader(f) if first<=int(e["step"])<=last and e["accepted"]=="true"]
    counts = dict(h2=0,hp=0,temperature=0,other=0)
    for a,b,s,e in zip(diag[:-1],diag[1:],steps,errors,strict=True):
        if (s["mode"]!="trbdf2" or s["step"]!=e["step"] or clock(s)!=clock(b)
                or clock(b)-clock(a)!=Fraction(float(s["dt_s"]))
                or not (0<float(s["wall_s"])<float("inf") and float(s["dt_s"])>0)
                or float(e["dt_s"])!=float(s["dt_s"])):
            raise ValueError("Different solver and diagnostic histories")
        key = {("x","2"):"h2",("x","1"):"hp",("T","0"):"temperature"}.get(
            (e["family"],e["component"]),"other")
        counts[key] += 1
    def endpoint(k,d):
        p = root/"ck"/f"ck_{k:09d}.h5"
        sha = file_digest(p)
        cfg,t,state = read(p,include_h2=False,precise=True)
        if (len(state["rho"])!=nz or t!=(float(d["time_s"]),float(d["time_lo_s"]))
                or sha!=file_digest(p)):
            raise ValueError("Different endpoint")
        return cfg,state,sha
    c,a,left = endpoint(first-1,diag[0])
    d,b,right = endpoint(last,diag[-1])
    # Use an original face exterior to all reported shock candidates.
    j = 24*{101:1,137:2,209:4}[nz]
    radius = a["r"][j]/R_SUN
    # Titan outputs NaN when it cannot locate a shock.
    shocks = [float(r["R_accretion_shock"]) for r in diag]
    if (c!=d or a["r"]!=b["r"] or a["r"][0]!=0 or
            not all(isnan(x) or 0<x<radius for x in shocks)):
        raise ValueError("Need common fixed aperture exterior to candidate")
    mass0,mass1 = (s["m"][j]/M_SUN for s in (a,b))
    seconds = float(clock(diag[-1])-clock(diag[0]))
    wall = fsum(float(r["wall_s"]) for r in steps)
    def total(k):
        return sum(int(s[k]) for s in steps)
    closure = check_closure(stages,tol)
    return dict(run=run,nz=nz,first=first,last=last,seconds=seconds,wall=wall,
                sim_per_wall=seconds/wall,radius=radius,mass0=mass0,mass1=mass1,
                rate=(mass1-mass0)*YEAR/seconds,
                surface0=diag[0]["M_surface"],surface1=diag[-1]["M_surface"],
                transfers=total("h2_transfers"),reuses=total("h2_reuses"),gmres=total("gmres"),
                retries=total("rejected_newton")+total("rejected_error"),
                stages=len(stages),double=sum(int(r["solves"])==2 for r in stages),
                closure=closure,**counts,shock_samples=sum(map(isfinite,shocks)),
                left_sha=left,right_sha=right)


if __name__=="__main__":
    roots = list(map(Path,sys.argv[1:4]))
    rows = [measure(r,*w) for r,w in zip(roots,WINDOWS,strict=True)]
    if len({r["radius"] for r in rows})!=1:
        raise ValueError("Different mass apertures")
    write(Path(sys.argv[4]),rows)
