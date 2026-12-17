"""Verify fixed-duration H₂ history trials against an original managed endpoint."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_later_cloud_steps import measure, proposed, read, require
from cloud_prefix import clock, pinned_provenance, valid_advance
from compare_cloud_states import differences, read as checkpoint, checkpoint_config
from native_collapse import verify_lines


def check_trace(events,stages,tol,depth):
    cursor=0
    methods=0
    for theta,stage in zip((.5,1.),stages,strict=True):
        predicted=False
        count=int(stage["solves"])
        predictions=0
        for i in range(1,count+1):
            x=events[cursor]
            cursor+=1
            require(int(x["solves"])==i and float(x["theta"])==theta and
                    x["predicted"]==str(predicted).lower(),"Incorrect predictor history")
            predictions+=predicted
            small=max(float(x[k]) for k in ("thermal","relative"))<=tol
            require((x["small"],x["accepted"])==(str(small).lower(),str(i==count).lower())
                    and (i==count)==(small and not predicted),"Premature exit")
            method=x["method"]
            require(method in ("fresh","secant","anderson"),"Unexpected prediction")
            predicted=method!="fresh"
            if predicted:
                require(i>=2 and not small,"Prediction before a second sample or after closure")
            if method=="anderson":
                require(i>=3 and depth>=2,"Insufficient samples")
                methods+=1
        require(count>0 and predictions==int(stage["predictions"]) and
                all(x[k]==stage[k] for k in ("newton","gmres","thermal","relative","thermal_zone")),
                "Unmatched final solve")
    require(cursor==len(events),"Extra iteration")
    return methods


def initial(source,run,base,first,refine):
    tol=base["solver"]["h2_coupling_tol"]/refine
    cfg=tomllib.loads((run/"config.toml").read_text())
    require(cfg==dict(base,solver=dict(base["solver"],h2_coupling_tol=tol)) and
            (source/"boundary.toml").read_bytes()==(run/"boundary.toml").read_bytes(),
            "Different inputs")
    # A tighter test stores the changed tolerance in the initial configuration.
    subprocess.run(["h5diff","-q",source/first,run/first,"/state","/state"],check=True)
    raw,_,_=checkpoint(run/first,precise=True)
    require(checkpoint_config(raw)==cfg and clock(source/first,precise=True)==clock(run/first,precise=True)
            and proposed(source/first)==proposed(run/first),"Initial checkpoint differs")
    return cfg,tol


def check_estimate(attempt,m,dt):
    require(float(attempt["dt"])==dt and float(attempt["emax"])==float(m["error"]),"Estimate mismatch")
    fields=("rho","temperature","radiation","chemistry","nuclear","velocity","convection")
    label=("rho","T","E","x","y","u","w")
    values=[float(attempt[k]) for k in fields]
    require(max(values)==float(m["error"]) and attempt["limiter"]==label[values.index(max(values))]
            and 0<=float(attempt["lw"])<=values[2],"Invalid error attribution")


def check(source,pin,root,step,arms):
    require(arms[0]=="1x1" and len(set(arms))==len(arms),"First replay must be the control")
    pinned_provenance(source,pin,[step-1,step])
    base=tomllib.loads((source/"config.toml").read_text())
    first=Path(f"ck/ck_{step-1:09d}.h5")
    end=Path(f"ck/ck_{step:09d}.h5")
    _,t,_,lo=clock(source/first,precise=True)
    _,target,dt,tail=clock(source/end,precise=True)
    require(dt==proposed(source/first) and valid_advance((t,lo),(target,tail),dt),
            "Expected a free, consecutive step")
    reference=None
    for arm in arms:
        depth,refine=map(int,arm.split("x"))
        require(min(depth,refine)>0,"Only positive depth and refinement factors")
        run=root/arm
        cfg,tol=initial(source,run,base,first,refine)
        if arm=="1x1":
            subprocess.run(["h5diff","-q",source/end,run/end],check=True)
        now,state,m=measure(run,step,cfg)
        require(now==(target,tail) and not m["retries"] and m["dt_s"]==dt,"Changed duration")
        event,=read(run/"solver.csv")
        attempt,=read(run/"attempts.csv")
        energy,=read(run/"conservation.csv")
        rad,=read(run/"radiation_budget.csv")
        stages=read(run/"h2_stages.csv")
        require(all(int(row["step"])==step for row in (event,attempt,energy,rad,*stages))
                and event["mode"]=="trbdf2","Unmatched ledgers")
        check_estimate(attempt,m,dt)
        verify_lines(stages,energy,dt,tol)
        events=read(run/"iterations.csv")
        count=check_trace(events,stages,tol,depth)
        if reference is None:
            reference=events
            escaped=float(energy["h2_escaped_erg"])
            control=state
        require(events[:2]==reference[:2],"Changed first two unaccelerated sweeps")
        require(control.keys()==state.keys(),"Changed state layout")
        gap={key:differences(target,key,control[key],state[key]) for key in ("r","rho","T","u","E_3","x_chem_2")}
        require(gap["r"]["changed"]==0,"Moving grid")
        delta,work,src,imb,line,held=(float(energy[key]) for key in
            ("dE_tot","flux_work","src_net","imbalance","h2_escaped_erg","h2_held_erg"))
        require(delta+work-src==imb,"Inconsistent energy ledger")
        yield dict(depth=depth,tolerance=tol,step=step,solves=len(events),anderson=count,newton=m["newton"],
                   gmres=m["gmres"],transfers=m["transfers"],coupling=m["coupling"],
                   error=m["error"],limiter=attempt["limiter"],zone=attempt["zone"],lw=attempt["lw"],
                   imbalance_erg=imb,escape_minus_held_erg=line-held,
                   remainder_over_work=math.fsum((imb,-line,held))/abs(work),
                   imbalance_over_work=m["imbalance"],radiation_absolute_erg=rad["absolute_erg"],
                   escape_change=(float(energy["h2_escaped_erg"])-escaped)/escaped,
                   T_relative=gap["T"]["max_fractional"],rho_relative=gap["rho"]["max_fractional"],
                   xH2_abs=gap["x_chem_2"]["max_abs"],velocity_cm_s=gap["u"]["max_abs"],
                   lw_relative=gap["E_3"]["relative_sup"],next_dt_s=proposed(run/end))


if __name__=="__main__":
    _,source,pin,root,step,*arms=sys.argv
    results=list(check(Path(source),Path(pin),Path(root),int(step),arms))
    writer=csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
