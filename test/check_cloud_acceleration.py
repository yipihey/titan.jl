"""Isolate error retries and rejected work on the Run 93 acceleration interval."""
import csv
import json
import math
from pathlib import Path
import sys
import tomllib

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


def coupling(root,first,last):
    """Separate stage count, Newton work and Krylov cost in the line solve."""
    tol=tomllib.loads((root/"config.toml").read_text())["solver"]["h2_coupling_tol"]
    def records(name):
        with (root/(name+".csv")).open() as stream:
            for r in csv.DictReader(stream):
                n=int(r["step"])
                if first<=n<=last:
                    yield r
                if n>last:
                    return
    stages=records("h2_stages")
    for n,r in zip(range(first,last+1),records("solver"),strict=True):
        pair=next(stages),next(stages)
        require(int(r["step"])==n and r["mode"]=="trbdf2" and
                [(int(x["step"]),x["stage"]) for x in pair]==[(n,"midpoint"),(n,"endpoint")],
                "Stage order differs")
        def total(key):
            return sum(int(x[key]) for x in pair)
        solves,newton,gmres=map(total,("solves","newton","gmres"))
        other=int(r["gmres"])-gmres
        rejected=int(r["rejected_error"])+int(r["rejected_newton"])
        require(solves>0 and newton==int(r["newton"])>0 and other>=0 and (rejected or not other),
                "Inconsistent iteration counts")
        require(all(0<=float(x[k])<=tol for x in pair for k in ("thermal","relative")),
                "H2 transfer did not close")
        yield dict(step=n,solves=solves,predictions=total("predictions"),newton=newton,gmres=gmres,
                   per_solve=newton/solves,per_newton=gmres/newton,rejected=rejected,
                   other_gmres=other,wall_s=r["wall_s"])
    require(next(stages,None) is None,"Extra stage")


if __name__=="__main__":
    if sys.argv[1:2]==["--coupling"]:
        _,_,root,first,last=sys.argv
        rows=list(coupling(Path(root),int(first),int(last)))
    else:
        rows = list(history(Path(sys.argv[1])))
    output = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    output.writeheader()
    output.writerows(rows)
