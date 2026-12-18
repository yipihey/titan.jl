"""Separate accepted linear work, rejected proposals and observed closure attempts.

Run after check_precision_span1495.audit or use ROOT NEW_OUTPUT FIRST LAST.
Each replay must begin with the same saved proposal and reach the same
two-part clock. Reaching a target can cap a step before the solver sees it.
"""
from itertools import batched, groupby
from math import isfinite
from pathlib import Path
import subprocess
import sys
import tomllib

from check_precision_span1495 import audit
from check_thermal_grid import lw_history
from cloud_hot_core import held_work
from cloud_prefix import attributes
from cloud_spectrum import check, checkpoint
from compare_projection_window import records, save


def steps(root, start, stop):
    pin = root/"pin"
    stages = batched(records(pin/"h2_stages.csv"),2)
    for k,row,pair in zip(range(start+1,stop+1),records(pin/"solver.csv"),stages,strict=True):
        work = held_work(row,pair)
        taken = work["gmres"]-work["outside_gmres"]
        check(k==int(row["step"]) and sum(int(r["newton"]) for r in pair)==int(row["newton"]),
              "Unaccounted accepted Newton work")
        proposed = float(attributes(checkpoint(root,k-1),"/meta/dt_next")[0])
        yield dict(step=k,proposed_s=proposed,accepted_s=float(row["dt_s"]),
                   rejected_newton=int(row["rejected_newton"]),rejected_error=int(row["rejected_error"]),
                   newton=int(row["newton"]),accepted_gmres=taken,**work)


def corrections(directory, tol):
    file = directory/"defect.csv"
    attempts = list(records(file)) if file.exists() else []
    for r in attempts:
        before,after,change,amount = (float(r[k]) for k in ("prev","post","change","step"))
        check(1<before and isfinite(before) and 0<=after and isfinite(after)
              and 0<amount<=change<=tol and float(r["dt"])>0 and float(r["theta"]) in (0.5,1.)
              and r["include_ir"] in ("true","false"),"Invalid correction")
    def key(row):
        return row["theta"],row["include_ir"]
    for (stage,ir), group in groupby(sorted(attempts,key=key),key):
        rows = list(group)
        peak = max(rows,key=lambda r:float(r["prev"]))
        yield dict(path=directory.name,theta=stage,include_ir=ir,second_passes=len(rows),
                   gas_passes=sum(float(r["post"])<=1 for r in rows),
                   improved=sum(float(r["post"])<float(r["prev"]) for r in rows),
                   peak_before=peak["prev"],shell=peak["zone"],after_at_peak_call=peak["post"],
                   peak_after=max(float(r["post"]) for r in rows),
                   max_change=max(float(r["change"]) for r in rows))


def compare(data,output,start,stop):
    root = data/"window"
    config = tomllib.loads((root/"config.toml").read_text())
    check(config["solver"]["correct_thermal_groups"],"Expected thermal corrections")
    managed = list(steps(root,start,stop))
    save(output/"linear.csv",managed)
    initial = checkpoint(root,start)
    exposure = list(lw_history(root,"managed",records(root/"pin"/"solver.csv"),start=initial))
    work = {row["path"]:row for row in records(output/"work.csv")}
    accepted = sum(r["accepted_gmres"] for r in managed)
    total = sum(r["gmres"] for r in managed)
    check(total==int(work["managed"]["gmres"]),"Incomplete linear ledger")
    reports = []
    passes = []
    first_steps = {}
    for name in ("matched","adaptive","grid2","grid4"):
        if name not in work:
            continue
        folder = data/name
        trial = list(records(folder/"sequence.csv"))
        exposure.extend(lw_history(root,name,trial,folder,start=initial))
        check(float(trial[0]["proposal_s"])==managed[0]["proposed_s"],"Changed first proposal")
        attempt = min(float(trial[0][k]) for k in ("proposal_s","cap_s"))
        endpoint = folder/f"trial-{start+1}.h5"
        if attempt in first_steps:
            subprocess.run(["h5diff","-q",endpoint,first_steps[attempt]],check=True)
        first_steps[attempt] = endpoint
        for r in trial:
            check(0<=int(r["thermal_accepted"])<=int(r["thermal_trials"]),"Inconsistent trial counts")
        if name=="matched":
            # Only quote a fixed-step comparison when every prescribed
            # time was met in one step without retries in the trial.
            check(all(int(r["step"])==m["step"] and float(r["dt_s"])==m["accepted_s"]
                      for r,m in zip(trial,managed,strict=True)), "Different step schedule")
        gmres = int(work[name]["gmres"])
        retries = sum(int(work[name][k]) for k in ("rejected_newton","rejected_error"))
        same = name=="matched" and retries==0
        reports.append(dict(path=name,steps=len(trial),retries=retries,
                            linear=gmres,managed_linear=total,managed_retained=accepted,
                            total_saved=total-gmres,
                            fixed_schedule_saved=accepted-gmres if same else None,
                            corrections=sum(int(r["thermal_trials"]) for r in trial),
                            installed=sum(int(r["thermal_accepted"]) for r in trial),
                            first_attempt_s=attempt))
        passes.extend(corrections(folder,config["solver"]["newton_tol"]))
    save(output/"effort.csv",reports)
    save(output/"lw.csv",exposure)
    if passes:
        save(output/"passes.csv",passes)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    root, dest = map(Path,sys.argv[1:3])
    first, last = map(int,sys.argv[3:])
    audit(root,dest,first,last,retry=False,refine=True)
    compare(root,dest,first,last)
