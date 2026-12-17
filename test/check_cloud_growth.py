"""Check timestep experiments against refined solutions at matched clocks."""
from collections import Counter
import csv
from dataclasses import dataclass, replace
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_later_cloud_steps import measure, proposed, read, require
from cloud_prefix import clock, file_digest, pinned_provenance, valid_advance
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import compare
from native_collapse import verify_lines
from check_cloud_acceleration import curvature_limit

@dataclass(frozen=True)
class Window:
    start: int
    digest: str
    target: float
    cases: tuple[str, ...]
    trace: bool = False
    target_lo: float = 0.

    @property
    def checkpoint(self):
        return f"ck/ck_{self.start:09d}.h5"


GROWTH = Window(77,"7f5e2e21ab743e1cb34aebf010ebac5f3a288393cf383a60368c1a250b013ad8",
                1.35e14,("control","hold","ref16","ref32"))
COUPLING = Window(116,"88153ad32baf21e4ac55ee4e4453e57f6a7e1aa78aeccd1fada1e02dbf949fa4",
                  1.373186e14,("control","individual","ref8","ref16"),True)


def call_summary(calls,attempts,solver,stages):
    """Reconcile individual gas solves, including both stages of discarded steps."""
    weights = (("midpoint",GAMMA),("endpoint",C2))
    retained = {(int(s["step"]),s["stage"]):s for s in stages}
    linear = Counter()
    cursor = 0
    saved = []
    for a in attempts:
        step = int(a["step"])
        accepted = float(a["emax"])<=1.2
        for label,weight in weights:
            start = cursor
            last = 0
            while cursor<len(calls):
                row = calls[cursor]
                if cursor>start and int(row["iteration"])==1:
                    break
                require((int(row["step"]),row["stage"])==(step,label)
                        and float(row["dt"])==weight*float(a["dt"])
                        and int(row["iteration"])==cursor-start+1
                        and row["predicted"] in ("true","false")
                        and row["converged"]=="true" and int(row["niters"])>=0
                        and int(row["gmres_stage"])>=last,"Unmatched Newton call")
                last = int(row["gmres_stage"])
                cursor += 1
            group = calls[start:cursor]
            require(group and group[0]["predicted"]==group[-1]["predicted"]=="false",
                    "Missing fresh gas solve")
            linear[step] += last
            if accepted:
                stage = retained.pop((step,label))
                require((len(group),sum(int(c["niters"]) for c in group),last,
                         sum(c["predicted"]=="true" for c in group))==
                        tuple(int(stage[k]) for k in ("solves","newton","gmres","predictions")),
                        "Call counts differ from accepted stage")
                saved.extend(group)
    require(not retained and cursor==len(calls) and
            linear=={int(s["step"]):int(s["gmres"]) for s in solver},"Unaccounted work")
    return dict(calls=len(calls),accepted_calls=len(saved),
                total_newton=sum(int(c["niters"]) for c in calls),
                max_newton=max(int(c["niters"]) for c in calls),
                max_accepted_newton=max(int(c["niters"]) for c in saved),
                cauchy=sum(int(c["ncauchy"]) for c in calls))


def work(source,folder,window=GROWTH):
    arm = folder.name
    require(arm in ("warm",*window.cases),"Unknown replay case")
    start = window.checkpoint
    require(file_digest(source/start)==window.digest,"Wrong starting checkpoint")
    cfg = tomllib.loads((source/"config.toml").read_text())
    for name in ("config.toml","boundary.toml"):
        require((source/name).read_bytes()==(folder/name).read_bytes(),"Changed "+name)
    subprocess.run(["h5diff","-q",source/start,folder/start],check=True)
    solver = read(folder/"solver.csv")
    energy = read(folder/"conservation.csv")
    estimates = read(folder/"attempts.csv")
    stages = read(folder/"h2_stages.csv")
    midpoints = read(folder/"radiation_midpoints.csv")
    first = window.start+1
    require(solver and [int(r["step"]) for r in solver]==list(range(first,first+len(solver))) and
            len(energy)==len(solver) and len(stages)==2*len(solver),"Incomplete ledgers")
    require([float(r["dt"]) for r in estimates]==[float(r["dt_s"]) for r in midpoints]
            and all(r["retry"]=="false" for r in midpoints),"Unaccounted radiation attempt")
    _,hi,_,lo = clock(source/start,precise=True)
    previous = hi,lo
    cap = (window.target-hi-lo)/int(arm[3:]) if arm.startswith("ref") else math.inf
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
        # A replay target can shorten the final step. Compare the entire
        # original prefix before the forced endpoint, including proposals.
        if arm in ("control","warm") and now!=(window.target,window.target_lo):
            subprocess.run(["h5diff","-q",source/"ck"/last.name,last],check=True)
        verify_lines(stages[2*i:2*i+2],energy[i],m["dt_s"],cfg["solver"]["h2_coupling_tol"])
        cost.append(m)
    require(offset==len(estimates) and (len(cost)==1 if arm=="warm" else previous==(window.target,window.target_lo)),
            "Unmatched time")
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
        central_T=state["T"][0],central_rho=state["rho"][0],central_xH2=state["x_chem_2"][0],
        **(call_summary(read(folder/"calls.csv"),estimates,solver,stages) if window.trace else {}))


def report(source,base,window=GROWTH,*,prediction=None):
    work(source,base/"warm",window)
    if prediction is not None:
        require(window==GROWTH,"Prediction requires the original growth interval")
        work(source,prediction/"warm",window)
        window = replace(window,cases=("control","hold","predict","ref16","ref32"))
    samples = [work(source,(prediction if name=="predict" else base)/name,window)
               for name in window.cases]
    if prediction is not None:
        verify_prediction(source,base,prediction)
    if window.trace:
        # At the first accepted step the policy affects only the next
        # proposal. Verify identical physics before comparing the paths.
        initial = f"ck/ck_{window.start+1:09d}.h5"
        a,b = [base/case/initial for case in window.cases[:2]]
        require(all(d["changed"]==0 for d in compare(a,b)) and proposed(a)<proposed(b),
                "Expected identical initial solves and a larger individual proposal")
    yield from compare_work(samples)


def compare_work(samples):
    """Compare work and terminal profiles against the last, finest sample."""
    fine,reference = samples[-1]
    for path,cost in samples:
        diffs = {d["field"]:d for d in compare(fine,path)}
        require(diffs["r"]["changed"]==0,"Grid changed")
        yield dict(**cost,T_K=diffs["T"]["max_abs"],T_rel=diffs["T"]["max_fractional"],
            rho_rel=diffs["rho"]["max_fractional"],xH2=diffs["x_chem_2"]["max_abs"],
            velocity_cm_s=diffs["u"]["max_abs"],lw_rel=diffs["E_3"]["relative_sup"],
            escaped_rel=abs(cost["escaped_erg"]/reference["escaped_erg"]-1))


def verify_prediction(source,base,prediction):
    """Verify the measured first step and the proposed caps, independently of the solver."""
    initial = "ck/ck_000000078.h5"
    trial = prediction/"predict"
    a,b = base/"control"/initial,trial/initial
    require(all(d["changed"]==0 for d in compare(a,b)) and proposed(b)<proposed(a),
            "Expected identical fields and a smaller initial proposal")
    old, = (r for r in read(source/"pin/solver.csv") if int(r["step"])==GROWTH.start)
    return verify_caps(trial,old)


def verify_caps(trial,old):
    active = 0
    for row in read(trial/"solver.csv"):
        dt,error = float(row["dt_s"]),float(row["error_estimate"])
        bound = curvature_limit(dt,error,float(old["dt_s"]),float(old["error_estimate"]))
        actual = proposed(trial/"ck"/f'ck_{int(row["step"]):09d}.h5')/dt
        # Power and square root evaluation in Julia and Python, followed
        # by multiply/divide round trips through the saved proposal.
        close = math.isclose(actual,bound,rel_tol=8*math.ulp(1.))
        require(actual<=bound or close,"Exceeded predicted growth")
        active += int(close)
        old = row
    require(active>0,"Predictor never engaged")
    return active


def stage_limits(root):
    """Reconstruct the high-iteration branch of 3895325d on Run 92."""
    pin = root/"pin"
    require(pinned_provenance(root,pin/"prefix.sha256",range(112,126))==
            "05e95979a7460697c68756a35d2742d6a385a586f3cf74bb05aba7772c9f3003",
            "Expected Run 92")
    solver = {int(r["step"]):r for r in read(pin/"solver.csv")}
    stages = read(pin/"h2_stages.csv")
    for step in range(113,126):
        event = solver[step]
        a,b = [r for r in stages if int(r["step"])==step]
        require(event["mode"]=="trbdf2" and event["next_limiter"]=="controller"
                and event["rejected_newton"]==event["rejected_error"]=="0"
                and (a["stage"],b["stage"])==("midpoint","endpoint"),
                "Unexpected controller branch")
        solves = int(a["solves"])+int(b["solves"])
        first,last = int(a["newton"]),int(b["newton"])
        require(first+last==int(event["newton"]) and
                int(a["gmres"])+int(b["gmres"])==int(event["gmres"]),
                "Additional work outside the recorded stages")
        error = float(event["error_estimate"])
        prev = float(solver[step-1]["error_estimate"])
        # With these preconditions the two Cauchy branches coincide.
        require(max(first,last)>=16 and 0.15<=error<=1.2 and prev>0,
                "Outside the high-iteration regime")
        cap = max(16/max(first,last),1. if error<0.5 else 0.75)
        controller = max(0.5,0.9*error**(-0.55)*prev**0.20)
        dt = float(event["dt_s"])
        actual = proposed(root/f"ck/ck_{step:09d}.h5")
        # Allow for Julia vs Python power evaluation in the PI factor.
        require(math.isclose(actual,dt*min(controller,cap),rel_tol=8*math.ulp(1.)),
                "Stage rule does not reproduce the saved proposal")
        if step<125:
            require(actual==float(solver[step+1]["dt_s"]),"Next attempt changed duration")
        yield dict(step=step,dt_s=dt,solves=solves,mid_newton=first,end_newton=last,
                   mean_newton=(first+last)/solves,error=error,pi_factor=controller,
                   work_cap=cap,cap_active=cap<controller,next_s=actual)


if __name__=="__main__":
    if sys.argv[1:2]==["--stages"]:
        rows = list(stage_limits(Path(sys.argv[2])))
    elif sys.argv[1:2]==["--coupling"]:
        rows = list(report(*map(Path,sys.argv[2:]),window=COUPLING))
    elif sys.argv[1:2]==["--predict"]:
        rows = list(report(*map(Path,sys.argv[2:4]),prediction=Path(sys.argv[4])))
    else:
        rows = list(report(*map(Path,sys.argv[1:])))
    output = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    output.writeheader()
    output.writerows(rows)
