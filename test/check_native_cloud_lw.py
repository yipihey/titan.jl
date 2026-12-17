"""Audit native z19 LW work. Run with PYTHONPATH=scripts, Python 3.11+ and HDF5 tools.

python3 -B test/check_native_cloud_lw.py ROOT NZ [--replay]
ROOT contains zNZ/ and traceNZ/. --replay requires the full repeated calculation.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from cloud_heat import powers
from cloud_prefix import continuation_step, file_digest, valid_advance
from compare_cloud_forces import snapshot
from lw_budget import band, shares

TARGET = 3.15576e12
REVISION = "120003318eaebd428f903c4f692fac9b82441a35"
INPUTS = {"config.toml":"9da3c5d3ea4305b293416dbac2e2eb767ee98d534d6a36fe0419bc96d0023ccf",
          "boundary.toml":"0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"}


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_replay(run, replay, start, end):
    for name in (*INPUTS, "diagnostics.csv", "export/frames.f32", "h2_stages.csv",
                 "conservation.csv", "radiation_budget.csv", "radiation_midpoints.csv"):
        require(file_digest(run/name)==file_digest(replay/name), "Changed "+name)
    for left, right in zip(read(run/"solver.csv"), read(replay/"solver.csv"), strict=True):
        for row in (left, right):
            del row["wall_s"]
        require(left==right, "Changed solver decisions")
    for i in range(start,end+1):
        name = f"ck/ck_{i:09d}.h5"
        subprocess.run(["h5diff", "-q", run/name, replay/name], check=True)


def time_terms(errors, dt):
    # The observer stores separate peaks for each group as well as their maximum.
    families = {r["family"]:float(r["value"]) for r in errors}
    bands = {f"E{g}" for g in range(1,7)}
    require(len(errors)==len(families) and set(families)==bands|{"rho","T","x","y","w","u","E"}
            and all(math.isfinite(x) and x>=0 for x in families.values()), "Missing error terms")
    require(families.pop("E")==max(families[g] for g in bands), "Wrong radiation maximum")
    peak = float(errors[0]["emax"])
    require(peak==max(families.values()) and all(float(r["emax"])==peak and
            float(r["dt"])==dt and float(r["limit"])==1.2 for r in errors), "Error mismatch")
    winner = max(families, key=families.get)
    component = next(int(r["component"]) for r in errors if r["family"]==winner)
    lw = families.pop("E3")
    return dict(winner=winner, component=component, error=peak, lw_error=lw,
                without_lw=max(families.values()))


def summarize(errors, corrections, dt, tol):
    require({float(r["theta"]) for r in corrections}=={0.5,1.}, "Incomplete Newton trace")
    return dict(**time_terms(errors,dt), newton=len(corrections),
                **stopping_counts(corrections,tol))


def stopping_counts(corrections, tol):
    """Include failed stage updates when supplied, even without a time estimate."""
    leading = alone = residual_only = 0
    for row in corrections:
        d,x,y,r,s = (float(row[k]) for k in ("dmax","lw","nonlw","residual","other"))
        require(all(0<=v<math.inf for v in (x,y,r,s)) and d==max(x,y), "Correction mismatch")
        leading += x>y
        alone += x>tol>=y
        # Ordinary step convergence has this additional residual cap. The
        # quasi-static and rescue paths have separate tests in NewtonKrylov.
        residual_only += d<=tol and r>max(10*tol,1e-8)>=s
    return dict(lw_largest=leading, lw_only_update=alone, lw_only_residual=residual_only)


def attempts(row, errors, corrections, tol):
    """Match full-step and stage durations, including rejected estimates."""
    gamma = 2-math.sqrt(2)
    scale = {0.5:gamma, 1.:(1-gamma)/(2-gamma)}
    durations = list(dict.fromkeys(float(e["dt"]) for e in errors))
    require(len(durations)==1+int(row["rejected_error"]) and durations[-1]==float(row["dt_s"]),
            "Missing attempts")
    used = 0
    for dt in durations:
        batch = [c for c in corrections if float(c["dt"])==scale[float(c["theta"])]*dt]
        used += len(batch)
        result = summarize([e for e in errors if float(e["dt"])==dt],batch,dt,tol)
        accepted = dt==durations[-1]
        require(accepted==(result["error"]<=1.2),"Different timestep decision")
        if accepted:
            require(result["newton"]==int(row["newton"]) and
                    result["error"]==float(row["error_estimate"]), "Changed accepted solve")
        yield dict(step=int(row["step"]),dt_s=dt,accepted=int(accepted),**result)
    require(used==len(corrections),"Unmatched corrections")


def audit(root,nz,replay,branch,all_attempts):
    origin = root/f"z{nz}"
    suffix = "-1M" if branch else ""
    run, trace = root/f"z{nz}{suffix}", root/f"trace{nz}{suffix}"
    start = continuation_step(origin,run) if branch else 0
    meta = json.loads((run/"provenance.json").read_bytes())
    require(meta["git"]==REVISION and meta["threads"]=="1" and not (run/"changes.patch").stat().st_size,
            "Unexpected solver")
    for name,digest in {**INPUTS, "Manifest.toml":meta["files"]["Manifest.toml"]}.items():
        require(file_digest(run/name)==digest, "Changed "+name)
    for name,digest in meta["files"].items():
        p = (run/"source"/name).resolve()
        require(p.is_relative_to((run/"source").resolve()) and file_digest(p)==digest, "Wrong source")
    status = tomllib.loads((run/"status.toml").read_text())
    cost = read(run/"solver.csv")
    require(status["state"]=="target" and status["step"]==start+len(cost) and status["nz"]==nz,
            "Incomplete run")
    if replay:
        verify_replay(run,trace,start,status["step"])
    errors = read(trace/"errors.csv")
    corrections = read(trace/"corrections.csv")
    initial = snapshot(origin,start)
    group,factor = band(initial.config["radiation"]["edges_ev"])
    tol = initial.config["solver"]["newton_tol"]
    previous = (initial.time,initial.time_lo)
    require(group==3 and previous==(TARGET if branch else 0.,0.),"Unexpected start")
    for i,(row,energy) in enumerate(zip(cost,read(run/"conservation.csv"),strict=True),start+1):
        require(int(row["step"])==int(energy["step"])==i and row["mode"]=="trbdf2" and
                row["rejected_newton"]=="0","Unexpected stage failure or step sequence")
        current = snapshot(run,i,initial_root=origin)
        clock = (current.time,current.time_lo)
        dt = float(row["dt_s"])
        require(clock==(float(row["time_s"]),float(row["time_lo_s"])) and
                valid_advance(previous,clock,dt), "Different clocks")
        previous = clock
        frame, state = current.frame,current.state
        trials = list(attempts(row, [r for r in errors if int(r["step"])==i],
                               [r for r in corrections if int(r["step"])==i],tol))
        all_attempts.extend(trials)
        check = {k:v for k,v in trials[-1].items() if k not in ("step","dt_s","accepted")}
        heat = powers(frame,state,nz)
        yield dict(step=i,time_s=clock[0],time_lo_s=clock[1],dt_s=dt,**check,
                   gmres=row["gmres"],wall_s=row["wall_s"],**shares(frame,group),
                   endpoint_unshielded_s_inv=factor*max(state["E_3"]),
                   T_c=state["T"][0],rho_c=state["rho"][0],xH2_c=state["x_chem_2"][0],
                   pressure_1=frame["mom_pressure"][0],gravity_1=frame["mom_gravity"][0],
                   net_1=frame["mom_net"][0],mass_solar=heat["mass_solar"],
                   h2_loss_erg_s=heat["h2_loss_erg_s"],h2_out_erg_s=heat["h2_out_erg_s"],
                   h2_escaped_erg=energy["h2_escaped_erg"],rel_imbalance=energy["rel_imbalance"])
    require(previous==(3.15576e13 if branch else TARGET,0.) and len(errors)==13*len(all_attempts) and
            len(corrections)==sum(r["newton"] for r in all_attempts),"Incomplete interval")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("nz",type=int,choices=(71,100))
    parser.add_argument("--replay",action="store_true")
    parser.add_argument("--branch",action="store_true")
    parser.add_argument("--attempts",action="store_true")
    args = parser.parse_args()
    trials = []
    rows = list(audit(args.root,args.nz,args.replay,args.branch,trials))
    if args.attempts:
        rows = trials
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
