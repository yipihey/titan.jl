"""Isolate error retries and rejected work on the Run 93 acceleration interval."""
import csv
import json
import math
from pathlib import Path
import sys

from check_later_cloud_steps import proposed, read, require
from cloud_prefix import clock, pinned_provenance, valid_advance


def curvature_limit(dt,error,old_dt,old_error):
    """Predict next step using the change of the inferred curvature time."""
    if min(old_dt,old_error,error)<=0:
        return math.inf
    ratio = (dt/old_dt)*math.sqrt(old_error/error)
    return max(.5,.9*ratio/math.sqrt(error))


def history(root):
    pin = root/"pin"
    steps = range(72,98)
    pinned_provenance(root,pin/"prefix.sha256",steps)
    source = json.loads((root/"provenance.json").read_text())
    require(source["git"]=="5cca66b4375fc5eb9ce5d0da346754240602c9fc","Wrong solver")
    solver = read(pin/"solver.csv")
    stages = read(pin/"h2_stages.csv")
    trials = read(pin/"radiation_midpoints.csv")
    require([int(row["step"]) for row in solver]==list(steps[1:]),"Missing solver steps")
    before = root/"ck"/"ck_000000072.h5"
    _,hi,_,lo = clock(before,precise=True)
    old_dt = old_err = 0.
    for s in solver:
        n = int(s["step"])
        dt,err = float(s["dt_s"]),float(s["error_estimate"])
        path = root/"ck"/f"ck_{n:09d}.h5"
        _,t,_,low = clock(path,precise=True)
        require(valid_advance((hi,lo),(t,low),dt) and (t,low)==(float(s["time_s"]),float(s["time_lo_s"])),
                "Inconsistent physical clock")
        attempts = [r for r in trials if int(r["step"])==n]
        rejected = int(s["rejected_error"])
        require(s["mode"]=="trbdf2" and int(s["rejected_newton"])==0
                and s["next_limiter"]=="controller" and 0<err<=1.2
                and len(attempts)==rejected+1 and all(r["retry"]=="false" for r in attempts)
                and float(attempts[-1]["dt_s"])==dt,"Unexpected timestep policy")
        trial,after = proposed(before),proposed(path)
        require(float(attempts[0]["dt_s"])==trial,"First attempt differs from proposal")
        if rejected:
            require(rejected==1 and .2*trial<=dt<=.7*trial and
                    math.isclose(after,dt*min(1.2,.9*err**(-.5)),rel_tol=4*math.ulp(1.)),
                    "Unexpected restart factor")
        calls = [r for r in stages if int(r["step"])==n]
        require([r["stage"] for r in calls]==["midpoint","endpoint"] and
                sum(int(r["newton"]) for r in calls)==int(s["newton"]),"Incomplete stages")
        retained = sum(int(r["gmres"]) for r in calls)
        lost = int(s["gmres"])-retained
        require(lost>=0 and (rejected or lost==0),"GMRES accounting error")
        yield dict(step=n,first_s=trial,accepted_s=dt,next_s=after,error=err,rejected=rejected,
                   retained=retained,lost=lost,wall_s=s["wall_s"],growth=after/dt,
                   predicted_cap=curvature_limit(dt,err,old_dt,old_err) if old_dt else None)
        before,hi,lo,old_dt,old_err = path,t,low,dt,err
    require(len(trials)==sum(1+int(s["rejected_error"]) for s in solver)
            and len(stages)==2*len(solver),"Extra ledger rows")


if __name__=="__main__":
    rows = list(history(Path(sys.argv[1])))
    output = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    output.writeheader()
    output.writerows(rows)
