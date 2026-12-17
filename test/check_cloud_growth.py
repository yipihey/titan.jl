"""Compare growth after a rejected time step with refinement at one clock."""
from collections import Counter
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_later_cloud_steps import measure, proposed, read, require
from cloud_prefix import clock, file_digest, valid_advance
from compare_cloud_states import compare
from native_collapse import verify_lines

TARGET = 1.35e14
START = "ck/ck_000000077.h5"
SOURCE = "7f5e2e21ab743e1cb34aebf010ebac5f3a288393cf383a60368c1a250b013ad8"


def work(source,folder):
    arm = folder.name
    cfg = tomllib.loads((source/"config.toml").read_text())
    for name in ("config.toml","boundary.toml"):
        require((source/name).read_bytes()==(folder/name).read_bytes(),"Changed "+name)
    subprocess.run(["h5diff","-q",source/START,folder/START],check=True)
    solver = read(folder/"solver.csv")
    energy = read(folder/"conservation.csv")
    estimates = read(folder/"attempts.csv")
    stages = read(folder/"h2_stages.csv")
    midpoints = read(folder/"radiation_midpoints.csv")
    require([int(r["step"]) for r in solver]==list(range(78,78+len(solver))) and
            len(energy)==len(solver) and len(stages)==2*len(solver),"Incomplete ledgers")
    require([float(r["dt"]) for r in estimates]==[float(r["dt_s"]) for r in midpoints]
            and all(r["retry"]=="false" for r in midpoints),"Unaccounted radiation attempt")
    _,hi,_,lo = clock(source/START,precise=True)
    previous = hi,lo
    cap = (TARGET-hi-lo)/int(arm[3:]) if arm.startswith("ref") else math.inf
    cost = []
    peaks = Counter()
    offset = 0
    for i,event in enumerate(solver):
        step = int(event["step"])
        now,state,m = measure(folder,step,cfg)
        require(event["mode"]=="trbdf2" and int(event["rejected_newton"])==0,
                "Expected pure time-error comparison")
        require(valid_advance(previous,now,m["dt_s"]) and m["dt_s"]<=cap,"Clock or cap mismatch")
        previous = now
        a = estimates[offset:offset+m["retries"]+1]
        offset += len(a)
        require(len(a)==m["retries"]+1 and all(int(r["step"])==step for r in a)
                and float(a[-1]["dt"])==m["dt_s"] and
                float(a[-1]["emax"])==float(m["error"])<=1.2,"Unexpected time decision")
        for r in a:
            values = [float(r[k]) for k in ("rho","temperature","radiation","chemistry",
                                              "nuclear","velocity","convection")]
            labels = ("rho","T","E","x","y","u","w")
            require(max(values)==float(r["emax"]) and 0<=float(r["lw"])<=values[2]
                    and r["limiter"]==labels[values.index(max(values))],
                    "Incorrect error components")
        for r in a[:-1]:
            require(float(r["emax"])>1.2,"Unexplained retry")
            peaks[r["limiter"]]+=1
        last = folder/f"ck/ck_{step:09d}.h5"
        if arm=="hold" and m["retries"]:
            require(proposed(last)<=m["dt_s"],"Grew immediately after error rejection")
        if arm in ("control","warm") and step<=82:
            subprocess.run(["h5diff","-q",source/"ck"/last.name,last],check=True)
        verify_lines(stages[2*i:2*i+2],energy[i],m["dt_s"],cfg["solver"]["h2_coupling_tol"])
        cost.append(m)
    require(offset==len(estimates) and (arm=="warm" or previous==(TARGET,0.)),"Unmatched time")
    def total(name):
        return math.fsum(float(row[name]) for row in energy)
    return last,dict(case=arm,steps=len(cost),attempts=offset,
        rejected=sum(peaks.values()),reject_drivers=" ".join(f"{k}={v}" for k,v in sorted(peaks.items())),
        accepted_newton=sum(m["newton"] for m in cost),
        linear=sum(m["gmres"] for m in cost),lost_linear=sum(m["gmres"]-m["accepted"] for m in cost),
        transfers=sum(int(m["transfers"]) for m in cost),
        seconds=math.fsum(float(m["wall_s"]) for m in cost),
        max_dt_s=max(m["dt_s"] for m in cost),max_error=max(float(m["error"]) for m in cost),
        max_lw_error=max(float(r["lw"]) for r in estimates),
        max_lw_exposure=max(m["lw_exposure"] for m in cost),
        max_h2_defect=max(m["coupling"] for m in cost),
        escaped_erg=total("h2_escaped_erg"),imbalance=abs(total("imbalance")/total("flux_work")),
        central_T=state["T"][0],central_rho=state["rho"][0],central_xH2=state["x_chem_2"][0])


def report(source,base):
    require(file_digest(source/START)==SOURCE,"Wrong starting checkpoint")
    work(source,base/"warm")
    samples = [work(source,base/name) for name in ("control","hold","ref16","ref32")]
    fine,reference = samples[-1]
    for path,cost in samples:
        diffs = {d["field"]:d for d in compare(fine,path)}
        require(diffs["r"]["changed"]==0,"Grid changed")
        yield dict(**cost,T_K=diffs["T"]["max_abs"],T_rel=diffs["T"]["max_fractional"],
            rho_rel=diffs["rho"]["max_fractional"],xH2=diffs["x_chem_2"]["max_abs"],
            velocity_cm_s=diffs["u"]["max_abs"],lw_rel=diffs["E_3"]["relative_sup"],
            escaped_rel=abs(cost["escaped_erg"]/reference["escaped_erg"]-1))


if __name__=="__main__":
    rows = list(report(*map(Path,sys.argv[1:])))
    output = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    output.writeheader()
    output.writerows(rows)
