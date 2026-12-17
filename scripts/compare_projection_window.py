"""Audit matched time, cost, energy, profiles and angular IR in a solver trial.

Usage: compare_projection_window.py RUN PREFIX TRIAL ANCHOR STOP NEW_OUTPUT [--refine COARSE PARTS]
On the quarter-step run add --intermediate HALF to compare successive
refinements at each full-step time, including the low part of the clock.
First verify PREFIX against RUN with cloud_prefix.py. Trial includes an
exact replay of ANCHOR for workspace initialization. Omit it from totals.
"""
import argparse
import csv
from decimal import localcontext
from itertools import groupby
import math
from pathlib import Path
import subprocess
import tomllib

from cloud_boundary_work import records
from cloud_energy_compare import observations
from cloud_line_budget import budgets
from cloud_prefix import pinned_provenance
from cloud_projection_compare import check_search, key
from cloud_ray_balance import balance, history, ray_grid
from cloud_retry_cost import C2, GAMMA, flag
from compare_cloud_states import compare, read
from compare_cloud_window import samples, proposal_log


def save(path, rows):
    data = list(rows)
    with path.open("x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=data[0],lineterminator="\n")
        out.writeheader()
        out.writerows(data)


def searches(rows,start,end,*,basis=False):
    previous = (start,0,0)
    for site,group in groupby(rows,key):
        step,solve,iteration = site
        if not (start<step<=end and solve>0 and iteration>0 and site>previous):
            raise ValueError("Misordered projection")
        previous = site
        trial = list(group)
        final,passed = check_search(trial)
        meta = {k:final[k] for k in ("dt","theta","k","masked")} if basis else {}
        yield dict(step=step,solve=solve,iteration=iteration,trials=len(trial),passed=passed,
                   initial=float(final["merit0"]),predicted=float(final["predicted"]),
                   minimum=min(float(r["merit"]) for r in trial),**meta)


def restricted(original,decisions,retries,start,end):
    """One restriction decision per exhausted search. Only refits get retried."""
    failed = (r for r in searches(original,start,end,basis=True) if not r["passed"])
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

    for (base,rounds,count),trial in zip(selected(),searches(retries,start,end,basis=True),strict=True):
        if key(base)!=key(trial) or any(base[k]!=trial[k] for k in ("initial","dt","theta","k","masked")):
            raise ValueError("Different initial iterate")
        yield dict(trial,rounds=rounds,selected=count)


def material(sequence,decisions,limit,*,reject=False):
    """Check the optional gas test after each otherwise closed H₂ refresh."""
    last_solve = 0
    action = "reject_stage" if reject else "repeat_solve"
    history_weight = 1+(1-GAMMA)**2/(GAMMA*(2-GAMMA))
    for step,(n,group) in zip(sequence,groupby(decisions,lambda r:int(r["step"])),strict=True):
        if int(step["step"])!=n:
            raise ValueError("Different material and accepted steps")
        active = int(step["goal"])>1
        done = []
        failures = 0
        failed = False
        for r in group:
            solve = int(r["solve"])
            ratio = float(r["ratio"])
            if not (solve>last_solve and 0<=ratio<math.inf and float(r["limit"])==limit
                    and 0<float(r["dt"])<math.inf and float(r["theta"]) in (.5,1.)
                    and all(0<=float(r[k])<=limit for k in ("relative","thermal"))
                    and math.isfinite(float(r["gas_erg"]))):
                raise ValueError("Invalid material balance")
            last_solve = solve
            failed = active and ratio>limit
            if failed!=flag(r,action):
                raise ValueError("Wrong material decision")
            failures += failed
            if not failed:
                done.append(r)
        if failed:
            raise ValueError("Missing accepted solve after gas check")
        # A discarded attempt can have a successful midpoint. The final
        # attempt supplies the last complete set of stages for this step.
        if step["mode"]=="trbdf2":
            stages = ((.5,GAMMA,history_weight),(1.,C2,1.))
        elif step["mode"] in ("be","be_fallback"):
            stages = ((1.,1.,1.),)
        else:
            raise ValueError("Unknown integration mode")
        accepted = done[-len(stages):]
        if len(done)!=len(stages) and not (int(step["rejected_newton"]) or int(step["rejected_error"])):
            raise ValueError("Unexpected discarded stages")
        gas = []
        for r,(theta,scale,weight) in zip(accepted,stages,strict=True):
            if (float(r["theta"]),float(r["dt"]))!=(theta,scale*float(step["dt_s"])):
                raise ValueError("Incorrect material stage")
            gas.append(weight*float(r["gas_erg"]))
        if active:
            count = {"rejected_stages" if reject else "repeats":failures}
            yield dict(step=n,**count,discarded_stages=len(done)-len(stages),
                       gas_erg=math.fsum(gas),peak_ratio=max(float(r["ratio"]) for r in accepted))


def held_checks(rows,outer,start,last,settings):
    """Match Newton exits to independent post-transfer gas measurements."""
    limit=settings["h2_coupling_tol"]
    prev_solve=0
    observed={}
    totals=[]
    for step,group in groupby(rows,lambda r:int(r["step"])):
        if step!=start+1+len(totals):
            raise ValueError("Missing held-field step")
        passes,misses=[],[]
        solves=0
        for solve,calls in groupby(group,lambda r:int(r["solve"])):
            if solve<=prev_solve:
                raise ValueError("Out of order gas solve")
            prev_solve=solve
            solves+=1
            previous=None
            for r in calls:
                ratio=float(r["ratio"])
                if not (0<=ratio<math.inf and float(r["limit"])==limit
                        and flag(r,"pass")==(ratio<=limit)
                        and 0<int(r["it"])<=settings["newton_max_iter"]
                        and r["site"] in ("correction","stalled")
                        and float(r["theta"]) in (.5,1.) and 0<float(r["dt"])<math.inf):
                    raise ValueError("Invalid Newton exit decision")
                if previous and (flag(previous,"pass") or previous["site"]=="stalled"
                                 or int(r["it"])<=int(previous["it"])
                                 or (r["dt"],r["theta"])!=(previous["dt"],previous["theta"])):
                    raise ValueError("Inconsistent Newton iteration")
                previous=r
                (passes if flag(r,"pass") else misses).append(ratio)
                if flag(r,"pass"):
                    observed[solve]=r
        if not passes:
            raise ValueError("No successful gas solves")
        totals.append(dict(step=step,solves_checked=solves,passed=len(passes),
                           refused=len(misses),max_pass=max(passes),max_refused=max(misses,default=None)))
    if len(totals)!=last-start:
        raise ValueError("Incomplete held-field history")
    # A successful gas solve need not pass line closure. Conversely
    # every post-closure sample must match a previously successful exit.
    for r in outer:
        if int(r["step"])<=start:
            continue
        check=observed.pop(int(r["solve"]),None)
        if (not check or flag(r,"repeat_solve") or
                any(r[k]!=check[k] for k in ("step","dt","theta","combined","thermalized",
                                              "gas_erg","peak","peak_erg","node","ratio","limit"))):
            raise ValueError("Unmatched post-transfer gas residual")
    return totals


def timestep_variation(anchor_dt,steps,*,limits=None):
    """Include all work but exclude forced landing intervals from variation.

    Each optional external limit comes from the preceding accepted step.
    Such a cap is part of the controller being tested. Only a stricter
    physical-time target terminates the sequence of freely chosen steps.
    """
    if limits is None:
        limits = [math.inf]*len(steps)
    intervals = [anchor_dt]
    landing = False
    for row,limit in zip(steps,limits,strict=True):
        if "cap_s" in row and float(row["cap_s"]) < min(float(row["proposal_s"]),limit):
            landing = True
        if not landing:
            intervals.append(float(row["dt_s"]))
    ratios = [b/a for a,b in zip(intervals,intervals[1:]) if a != b]
    return dict(free_steps=len(intervals)-1,
                landing_rejections=sum(int(r["rejected_newton"])+int(r["rejected_error"])
                                       for r in steps[len(intervals)-1:]),
                accepted_newton=sum(int(r["accepted_newton"] if "accepted_newton" in r else r["newton"])
                                    for r in steps),
                largest_drop=1-min([1.0,*ratios]),
                reversals=sum((a<1)!=(b<1) for a,b in zip(ratios,ratios[1:])),
                log_variation=math.fsum(abs(math.log(x)) for x in ratios))


def reference_window(prefix,start,stop,*,slice_clock=None):
    original = []
    anchor = (0,(0.,0.)) if slice_clock is None else (start,slice_clock)
    for row,c,rad,lines in zip(records(prefix/"solver.csv"),records(prefix/"conservation.csv"),
                               records(prefix/"radiation_budget.csv"),budgets([prefix],anchor=anchor),strict=True):
        if start<int(row["step"])<=stop:
            original.append(dict(row,**{k:c[k] for k in ("dE_tot","flux_work","src_net","imbalance")},
                transfers=row["h2_transfers"],reuses=row["h2_reuses"],
                absolute_erg=rad["absolute_erg"],escaped_erg=lines["escaped_erg"],
                held_erg=c["h2_held_erg"]))
    if [int(r["step"]) for r in original] != list(range(start+1,stop+1)):
        raise ValueError("Incomplete reference window")
    return original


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


def matched_profiles(root,trial,original,steps):
    """Compare only coincident clocks on two independently controlled paths."""
    def epoch(row):
        return float(row["time_s"]),float(row["time_lo_s"])
    by_time = {epoch(r):int(r["step"]) for r in original}
    if len(by_time)!=len(original):
        raise ValueError("Duplicate reference clock")
    for row in steps:
        time = epoch(row)
        if time in by_time:
            k,j = by_time[time],int(row["step"])
            for delta in compare(root/"ck"/f"ck_{k:09d}.h5",trial/f"trial-{j}.h5"):
                yield dict(reference_step=k,trial_step=j,time_lo_s=time[1],**delta)


def shared_states(coarse,trial,samples_by_time,parts):
    """Compare all state profiles at matching coarse clocks, including clock tails."""
    by_clock = {(r["time_s"],r["time_lo_s"]):r for r in samples_by_time}
    for i,row in enumerate(records(coarse/"sequence.csv")):
        if i==0:
            continue
        match = by_clock.get((float(row["time_s"]),float(row["time_lo_s"])))
        if match is None or match["goal"]!=1+i*parts:
            raise ValueError("Missing coarse trial clock")
        a = coarse/f"trial-{int(row['step'])}.h5"
        b = trial/f"trial-{match['step']}.h5"
        if parts==1:
            subprocess.run(["h5diff","-q",a,b],check=True)
        for diff in compare(a,b):
            yield dict(coarse_step=int(row["step"]),fine_step=match["step"],**diff)


def successive_states(shared,half,half_log,quarter):
    """Use actual accepted steps. Extra retries can change their numbering."""
    earlier = {(r["time_s"],r["time_lo_s"]):r for r in half_log}
    for k,(_,rows) in enumerate(groupby(shared,lambda r:r["coarse_step"]),1):
        fields = list(rows)
        fine = fields[0]["fine_step"]
        b = quarter/f"trial-{fine}.h5"
        _,clock,_ = read(b,precise=True)
        mid = earlier.get(clock)
        if not mid or mid["goal"]!=1+2*k:
            raise ValueError("Missing intermediate clock")
        a = half/f"trial-{mid['step']}.h5"
        for row,diff in zip(fields,compare(a,b),strict=True):
            if row["field"]!=diff["field"] or row["entries"]!=diff["entries"]:
                raise ValueError("Different refinement fields")
            yield dict(coarse_step=row["coarse_step"],half_step=mid["step"],quarter_step=fine,
                       time_lo_s=clock[1],**diff)


def audit(root,prefix,trial,start,stop,out,refine=None,intermediate=None,held=None,held_after=None):
    if intermediate is not None and (refine is None or refine[1]!=4):
        raise ValueError("Use --intermediate only with --refine COARSE 4")
    pin = prefix/"prefix.sha256"
    pinned_provenance(root,pin,[0])
    log = list(samples(root,pin,trial,start,stop,0,refine=refine))
    end = trial/f"trial-{log[-1]['step']}.h5"
    ref = root/"ck"/f"ck_{stop:09d}.h5"
    original = reference_window(prefix,start,stop)
    runs = [dict(r,absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])
            for r,rad,cost in zip(*(records(trial/(k+".csv")) for k in ("sequence","radiation","cost")),
                                  strict=True) if int(r["goal"])>1]
    results = [summary("reference",original),summary("projected",runs)]
    if results[0]["duration_s"]!=results[1]["duration_s"]:
        raise ValueError("Unmatched total duration")
    phases = list(angular(root,ref,end))
    fields = list(compare(ref,end))
    search = trial/"search.csv"
    last = int(log[-1]["step"])
    attempts = list(searches(records(search),start,last)) if search.exists() else []
    native = (trial/"admission.csv").exists()
    if native and (search.exists() or (trial/"material.csv").exists()):
        raise ValueError("Native trial contains a projection or an outer retry")
    decisions = trial/("admission.csv" if native else "material.csv")
    if decisions.exists():
        limit = tomllib.loads((root/"config.toml").read_text())["solver"]["h2_coupling_tol"]
        checks = list(material(records(trial/"sequence.csv"),records(decisions),limit,reject=native))
        results[1]["path"] = "native_retry" if native else "projected_gas"
    else:
        checks = []
    restrictions = trial/"restrictions.csv"
    decreases = trial/"decreases.csv"
    refits = []
    if restrictions.exists() or decreases.exists():
        if native or not checks:
            raise ValueError("Missing material history for decrease trial")
        refits = list(restricted(records(search),records(restrictions),
                                 records(decreases) if decreases.exists() else (),start,last))
        if refits:
            before,after = observations(trial,"decreases")
            for row in refits:
                site = key(row)
                if (site in after)!=row["passed"]:
                    raise ValueError("Missing accepted refit")
                row.update(gas_before=before.get(site),gas_after=after.get(site))
        results[1]["path"] = "projected_decreases"
    shared = []
    if refine is not None:
        if native or not checks:
            raise ValueError("Expected a gas-checked projection series")
        shared = list(shared_states(refine[0],trial,log,refine[1]))
        results[1]["path"] = f"projected_decreases_{refine[1]}"
    successive = []
    if intermediate is not None:
        half_log = samples(root,pin,intermediate,start,stop,0,refine=(refine[0],2))
        successive = list(successive_states(shared,intermediate,half_log,trial))
    # A line iteration replay has a trace in place of a projection search.
    # Identify the path only when its accepted stages reconcile with the
    # step ledger and the predictor is enabled after the control.
    stages,matched = [],[]
    depth=(trial/"depth.csv").exists()
    if depth or (trial/"iterations.csv").exists():
        from cloud_line_work import window
        if checks or attempts or refine or (depth and (trial/"iterations.csv").exists()):
            raise ValueError("Ambiguous solver trial")
        solver = tomllib.loads((root/"config.toml").read_text())["solver"]
        adaptive = depth or "defer" in next(records(trial/"iterations.csv"))
        if adaptive and solver.get("h2_iteration")!="secant":
            raise ValueError("Expected secant reference")
        stages = list(window(trial,solver["h2_coupling_tol"],predict=True,
                             forecast=solver if adaptive else None))
        if len(stages)!=len(runs)+1:
            raise ValueError("Missing H₂ iteration work")
        matched = list(matched_profiles(root,trial,original,runs))
        if not matched or matched[-1]["reference_step"]!=stop or matched[-1]["trial_step"]!=last:
            raise ValueError("The final profiles must share both parts of the clock")
        results[1]["path"] = phases[1]["path"] = "depth2" if depth else "forecast" if adaptive else "secant"
    external = proposal_log(trial)
    if external:
        if checks or attempts or refine or stages:
            raise ValueError("Ambiguous timestep trial")
        results[1]["path"] = phases[1]["path"] = external.stem
        matched = list(matched_profiles(root,trial,original,runs))
        anchor_dt = float(next(records(trial/"sequence.csv"))["dt_s"])
        limits = [float(row["limit"]) for row in records(external)]
        results[0].update(timestep_variation(anchor_dt,original))
        results[1].update(timestep_variation(anchor_dt,runs,limits=limits[:-1]))
    inner=[]
    if held_after is not None and held is None:
        raise ValueError("Delayed switch requires an inner gas probe")
    if (trial/"held.csv").exists() != (held is not None):
        raise ValueError("Specify --held exit or merit only for inner gas trials")
    if held is not None:
        if native or not checks:
            raise ValueError("Missing independent post-transfer checks")
        settings=tomllib.loads((root/"config.toml").read_text())["solver"]
        switch=start
        if held_after is not None:
            switch,baseline=held_after
            if not start<switch<last:
                raise ValueError("Invalid gas switch step")
            for k in range(start+1,switch+1):
                filename=f"trial-{k}.h5"
                subprocess.run(["h5diff","-q",baseline/filename,trial/filename],check=True)
        inner=held_checks(records(trial/"held.csv"),records(decisions),switch,last,settings)
        results[1]["path"]+="_held_"+held
        if held_after is not None:
            results[1]["path"]+=f"_after_{switch}"
    out.mkdir()
    for name,rows in (("inner",inner),("successive",successive),("shared",shared),("refits",refits),
                      ("checked",checks),("attempts",attempts),("line-work",stages),
                      ("matched",matched)):
        if rows:
            save(out/(name+".csv"),rows)
    save(out/"samples.csv",log)
    save(out/"fields.csv",fields)
    save(out/"angular.csv",phases[:2])
    save(out/"directions.csv",phases[2:])
    save(out/"summary.csv",results)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("root","prefix","trial","start","stop","out"):
        parser.add_argument(arg,type=int if arg in ("start","stop") else Path)
    parser.add_argument("--refine",nargs=2,metavar=("COARSE","PARTS"))
    parser.add_argument("--intermediate",type=Path)
    parser.add_argument("--held",choices=["exit","merit"],help="Gas probe used inside Newton")
    parser.add_argument("--held-after",nargs=2,metavar=("STEP","BASELINE"))
    args = parser.parse_args()
    if args.refine:
        args.refine = Path(args.refine[0]),int(args.refine[1])
    if args.held_after:
        args.held_after = int(args.held_after[0]),Path(args.held_after[1])
    audit(**vars(args))
