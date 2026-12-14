"""Audit matched time, cost, energy, profiles and angular IR in a projected trial.

Usage: compare_projection_window.py RUN PREFIX TRIAL ANCHOR STOP NEW_OUTPUT
First verify PREFIX against RUN with cloud_prefix.py. Trial includes an
exact replay of ANCHOR for workspace initialization. Omit it from totals.
"""
import csv
from decimal import localcontext
from itertools import groupby
import math
from pathlib import Path
import sys
import tomllib

from cloud_boundary_work import records
from cloud_line_budget import budgets
from cloud_prefix import pinned_provenance
from cloud_projection_compare import check_search, key
from cloud_ray_balance import balance, history, ray_grid
from cloud_retry_cost import C2, GAMMA, flag
from compare_cloud_states import compare, read
from compare_cloud_window import samples


def save(path, rows):
    data = list(rows)
    with path.open("x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=data[0],lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def searches(rows,start,end):
    previous = (start,0,0)
    for site,group in groupby(rows,key):
        step,solve,iteration = site
        if not (start<step<=end and solve>0 and iteration>0 and site>previous):
            raise ValueError("Misordered projection")
        previous = site
        trial = list(group)
        final,passed = check_search(trial)
        yield dict(step=step,solve=solve,iteration=iteration,trials=len(trial),passed=passed,
                   initial=float(final["merit0"]),predicted=float(final["predicted"]),
                   minimum=min(float(r["merit"]) for r in trial))


def restricted(original,decisions,retries,start,end):
    """One restriction decision per exhausted search. Only refits get retried."""
    failed = (r for r in searches(original,start,end) if not r["passed"])
    def selected():
        for base,row in zip(failed,decisions,strict=True):
            if key(base)!=key(row):
                raise ValueError("Unmatched restriction")
            if row["rounds"]==row["selected"]=="missing":
                continue
            rounds,count = int(row["rounds"]),int(row["selected"])
            if rounds==count==0:
                continue
            if not 1<=rounds<=count:
                raise ValueError("Invalid refit counts")
            yield base,rounds,count

    for (base,rounds,count),trial in zip(selected(),searches(retries,start,end),strict=True):
        if key(base)!=key(trial) or base["initial"]!=trial["initial"]:
            raise ValueError("Different initial iterate")
        yield dict(trial,rounds=rounds,selected=count)


def material(sequence,decisions,limit):
    """Check the optional gas test after each otherwise closed H₂ refresh."""
    last_solve = 0
    history_weight = 1+(1-GAMMA)**2/(GAMMA*(2-GAMMA))
    for step,(n,group) in zip(sequence,groupby(decisions,lambda r:int(r["step"])),strict=True):
        if int(step["step"])!=n:
            raise ValueError("Different material and accepted steps")
        active = int(step["goal"])==2
        done = []
        repeats = 0
        repeat = False
        for r in group:
            solve = int(r["solve"])
            ratio = float(r["ratio"])
            if not (solve>last_solve and 0<=ratio<math.inf and float(r["limit"])==limit
                    and all(0<=float(r[k])<=limit for k in ("relative","thermal"))
                    and math.isfinite(float(r["gas_erg"]))):
                raise ValueError("Invalid material balance")
            last_solve = solve
            repeat = active and ratio>limit
            if repeat!=flag(r,"repeat_solve"):
                raise ValueError("Wrong material decision")
            repeats += repeat
            if not repeat:
                done.append(r)
        if repeat:
            raise ValueError("Missing accepted solve after gas check")
        # A discarded attempt can have a successful midpoint. The final
        # attempt supplies the last complete set of stages for this step.
        stages = ((.5,GAMMA,history_weight),(1.,C2,1.)) if step["mode"]=="trbdf2" else ((1.,1.,1.),)
        accepted = done[-len(stages):]
        if len(done)!=len(stages) and not (int(step["rejected_newton"]) or int(step["rejected_error"])):
            raise ValueError("Unexpected discarded stages")
        gas = []
        for r,(theta,scale,weight) in zip(accepted,stages,strict=True):
            if (float(r["theta"]),float(r["dt"]))!=(theta,scale*float(step["dt_s"])):
                raise ValueError("Incorrect material stage")
            gas.append(weight*float(r["gas_erg"]))
        if active:
            yield dict(step=n,repeats=repeats,discarded_stages=len(done)-len(stages),
                       gas_erg=math.fsum(gas),peak_ratio=max(float(r["ratio"]) for r in accepted))


def summary(name, steps):
    def total(key):
        return math.fsum(float(r[key]) for r in steps)
    def magnitude(key):
        return math.fsum(abs(float(r[key])) for r in steps)
    line = []
    for row in steps:
        change,flux,src,error = (float(row[k]) for k in ("dE_tot","flux_work","src_net","imbalance"))
        if change+flux-src != error or not math.isfinite(error):
            raise ValueError("Mismatched energy budget")
        if not (0<float(row["wall_s"])<math.inf and 0<=float(row["absolute_erg"])<math.inf):
            raise ValueError("Invalid duration or radiation budget")
        gap = float(row["escaped_erg"])-float(row["held_erg"])
        if not math.isfinite(gap):
            raise ValueError("Invalid H2 energy")
        line.append(gap)
    work = {key:sum(int(r[key]) for r in steps)
            for key in ("gmres","transfers","reuses","rejected_newton","rejected_error")}
    return dict(path=name,steps=len(steps),be=sum(r["mode"].startswith("be") for r in steps),
                duration_s=total("dt_s"),wall_s=total("wall_s"),**work,
                escaped_erg=total("escaped_erg"),escaped_minus_held_erg=math.fsum(line),
                absolute_line_gap_erg=math.fsum(map(abs,line)),imbalance_erg=total("imbalance"),
                absolute_erg=magnitude("imbalance"),continuum_abs_erg=total("absolute_erg"),
                abs_per_escape=magnitude("imbalance")/magnitude("escaped_erg"))


def angular(root,ref,trial):
    # Include both compensated tails before comparing opposing rays.
    with localcontext() as ctx:
        ctx.prec = 80
        initial,radii,bath,grid = ray_grid(root/"ck/ck_000000000.h5")
        columns = []
        for name,path in (("reference",ref),("projected",trial)):
            cfg,_,s = read(path,precise=True)
            if cfg!=initial or s["r"]!=radii:
                raise ValueError("Different bath or angular grid")
            c = history(path,len(grid))
            columns.append(c)
            yield dict(path=name,**balance(bath,grid,c,s["E_1"],s["ir_lo"]))
        a,b = columns
        for d in range(2):
            gaps = [abs((u-v)+(x-y)) for u,v,x,y in zip(a[d],b[d],a[d+2],b[d+2],strict=True)]
            j = gaps.index(max(gaps))
            yield dict(path=("inward","outward")[d],ray_entry=j+1,
                       abs_gap_erg_cm3=float(gaps[j]),abs_gap_over_bath=float(gaps[j]/bath))


def audit(root,prefix,trial,start,stop,out):
    pin = prefix/"prefix.sha256"
    pinned_provenance(root,pin,[0])
    log = list(samples(root,pin,trial,start,stop,0))
    end = trial/f"trial-{log[-1]['step']}.h5"
    ref = root/"ck"/f"ck_{stop:09d}.h5"
    original = []
    for row,c,rad,lines in zip(records(prefix/"solver.csv"),records(prefix/"conservation.csv"),
                               records(prefix/"radiation_budget.csv"),budgets([prefix]),strict=True):
        if start<int(row["step"])<=stop:
            original.append(dict(row,**{k:c[k] for k in ("dE_tot","flux_work","src_net","imbalance")},
                transfers=row["h2_transfers"],reuses=row["h2_reuses"],
                absolute_erg=rad["absolute_erg"],escaped_erg=lines["escaped_erg"],
                held_erg=c["h2_held_erg"]))
    if len(original)!=stop-start:
        raise ValueError("Incomplete reference window")
    runs = [dict(r,absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])
            for r,rad,cost in zip(*(records(trial/(k+".csv")) for k in ("sequence","radiation","cost")),
                                  strict=True) if int(r["goal"])==2]
    results = [summary("reference",original),summary("projected",runs)]
    if results[0]["duration_s"]!=results[1]["duration_s"]:
        raise ValueError("Unmatched total duration")
    phases = list(angular(root,ref,end))
    fields = list(compare(ref,end))
    search = trial/"search.csv"
    last = int(log[-1]["step"])
    attempts = list(searches(records(search),start,last)) if search.exists() else []
    if (trial/"material.csv").exists():
        limit = tomllib.loads((root/"config.toml").read_text())["solver"]["h2_coupling_tol"]
        checks = list(material(records(trial/"sequence.csv"),records(trial/"material.csv"),limit))
        results[1]["path"] = "projected_gas"
    else:
        checks = []
    restrictions = trial/"restrictions.csv"
    decreases = trial/"decreases.csv"
    refits = []
    if restrictions.exists() or decreases.exists():
        if not checks:
            raise ValueError("Missing material history for decrease trial")
        refits = list(restricted(records(search),records(restrictions),
                                 records(decreases) if decreases.exists() else (),start,last))
        results[1]["path"] = "projected_decreases"
    out.mkdir()
    if refits:
        save(out/"refits.csv",refits)
    if checks:
        save(out/"checked.csv",checks)
    if attempts:
        save(out/"attempts.csv",attempts)
    save(out/"samples.csv",log)
    save(out/"fields.csv",fields)
    save(out/"angular.csv",phases[:2])
    save(out/"directions.csv",phases[2:])
    save(out/"summary.csv",results)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:6]),Path(sys.argv[6]))
