"""Account for every recorded GMRES iteration at an archived step.

Report one row per Newton solve including failed solves and any post-solve
checks. The largest residual entering a linearization locates a defect.
It does not by itself explain the conditioning of the linear system.
"""
from collections import Counter
from pathlib import Path
import csv
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require


def work(control,trial,*,newton_only=False,compare_retries=False):
    cost, = read(trial/"solver.csv")
    step = int(cost["step"])
    ref, = [r for r in read(control/"solver.csv") if int(r["step"])==step]
    for row in (ref,cost):
        del row["wall_s"]
    if compare_retries:
        require(newton_only and int(cost["gmres"])<=int(ref["gmres"]),"Extra Krylov work")
    ignored = {"gmres"} if compare_retries else set()
    require(ref.keys()==cost.keys() and all(ref[k]==cost[k] for k in ref.keys()-ignored),
            "Changed step or work")
    for k in (step-1,step):
        file = f"ck/ck_{k:09d}.h5"
        subprocess.run(["h5diff","-q",control/file,trial/file],check=True)
    cfg = tomllib.loads((control/"config.toml").read_text())
    yield from account(trial,cost,cfg,newton_only=newton_only)


def account(trial,cost,cfg,*,newton_only=False):
    """Check the trace internally even when testing a different solver."""
    require(cfg["radiation"]["ngroups"]==6 and cfg["radiation"]["edges_ev"][1:3]==
            [11.2,13.58993546844375],"Unexpected LW group")
    starts = read(trial/"residuals.csv")
    calls = read(trial/"returns.csv")
    updates = read(trial/"corrections.csv")
    tol = cfg["solver"]["newton_tol"]
    rays = {} if newton_only else {int(r["call"]):r for r in read(trial/"rays.csv")}
    prev = seen = 0
    for i,end in enumerate(calls,1):
        require(i==int(end["call"]),"Missing Newton solve")
        group = [r for r in starts if int(r["call"])==i]
        require(group and int(group[0]["gmres"])==prev,"Unaccounted linear work")
        count = Counter()
        reuse = 0
        for j,row in enumerate(group):
            require(row["dt"]==end["dt"] and row["theta"]==end["theta"],"Wrong stage")
            next_row = group[j+1] if j+1<len(group) else end
            charge = int(next_row["gmres"])-int(row["gmres"])
            require(charge>=0,"Inverted work counters")
            if row["reuse"]=="true":
                reuse += charge
            count[int(row["zone"]),int(row["eq"])] += charge
        (zone,eq),number = count.most_common(1)[0]
        # Use cumulative work to distinguish repeated stages of the same duration.
        current = [r for r in updates if prev < int(r["gmres_total"]) <= int(end["gmres"])]
        seen += len(current)
        # An unsuccessful final line search can exit without committing
        # its correction. Account for its Krylov work at the input row.
        skipped = int(end["niters"])-len(current)
        require((skipped==0 or (skipped==1 and newton_only and end["converged"]=="false"
                                 and int(group[-1]["it"])==int(end["niters"]))) and all(
            r["dt"]==end["dt"] and r["theta"]==end["theta"] and int(r["it"])==j
            for j,r in enumerate(current,1)), "Missing update or zero-work iteration")
        lw_only = sum(float(r["lw"])>tol>=float(r["nonlw"]) for r in current)
        ray = rays.get(i)
        require(ray is None or (ray["dt"]==end["dt"] and ray["theta"]==end["theta"]
                and end["converged"]=="true"),"Mismatched post-Newton test")
        extra = {}
        if newton_only:
            extra = dict(updates=len(current),
                         lw_work=sum(v for (_,eq),v in count.items() if eq in (10,11)),
                         lw_residual_only=sum(float(r["residual"])>tol>=float(r["other"])
                                              for r in current))
        yield dict(**end,linear_work=sum(count.values()),reused_work=reuse,dominant_zone=zone,
                   dominant_row=eq,work_at_peak=number,first_row=group[0]["eq"],
                   first_zone=group[0]["zone"],last_row=group[-1]["eq"],last_zone=group[-1]["zone"],
                   last_residual=group[-1]["largest"],ir_pass=None if ray is None else ray["ok"],
                   ir_split=None if ray is None else ray["split"],lw_only=lw_only,
                   final_lw=current[-1]["residual"] if current else None,
                   final_other=current[-1]["other"] if current else None,**extra)
        prev = int(end["gmres"])
    require(len(updates)==seen,"Extra updates")
    require(prev==int(cost["gmres"]),"Missing GMRES work")


if __name__ == "__main__":
    args = sys.argv[1:]
    newton = args[:1]==["--newton"]
    rows = list(work(*map(Path,args[1:] if newton else args),newton_only=newton))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
