"""Test whether counting nested iterations separately helps at fixed elapsed time."""
import math
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

from check_guarded_lw import checkpoint_config, clock, contract, costs, digest, native, rows, save
from check_integrated_lw import accumulated
from check_ir_coupled import clock_after
from check_lw_line_depth import SCRIPTS, field_errors
from check_lw_line_span import SERIES, audit_leg
from check_lw_native import audit_solver
from check_mixed_lw import response
from cloud_retry_cost import C2
from compare_cloud_states import read
from lw_budget import band


def exposure(parent,run,steps,*,pulse=False,total=None):
    """Unshielded dissociation exposure at the actual rate quadrature points."""
    config,start,old=read(run/"initial.h5",precise=True) if pulse else native(parent,steps[0]-1)
    cfg=checkpoint_config(config)
    group,factor=band(cfg["radiation"]["edges_ev"])
    assert group==3
    history=rows(run/"verification.csv")
    if total is None:
        total=[0.]*len(old["E_3"])
    assert len(total)==len(old["E_3"])
    for k,row in zip(steps,rows(run/"steps.csv")[:len(steps)],strict=True):
        actual,t,gas=native(run,k,synthetic=pulse)
        dt=float(row["dt"])
        assert int(row["step"])==k and t==clock(row)==clock_after(start,dt)
        assert actual==config and old["r"]==gas["r"]
        # The final gas solve's post-Newton check has the TR state in column E.
        last=[r for r in history if int(r["step"])==k and r["theta"]=="0.5"][-1]
        assert last["status"]=="resolved" and last["pass"]=="1"
        tr=rows(run/f"check-{last['solve']}/shells.csv")
        assert all(int(r["k"])==i and r["iter"]=="0" and r["step"]==last["step"]
                   and r["solve"]==last["solve"] for i,r in enumerate(tr,1))
        middle=[float(r["E"]) for r in tr]
        dose=[]
        for i,(a,b,c) in enumerate(zip(old["E_3"],middle,gas["E_3"],strict=True)):
            assert min(a,b,c)>=0 and max(a,b,c)<math.inf
            d=dt*factor*((1-C2)*(.5*a+.5*b)+C2*c)
            dose.append(d)
            total[i]+=d
        # Only the endpoint has a full archived density/temperature profile
        # and hence an independently reconstructible shielding column.
        sensitivity=response(SimpleNamespace(state=gas,config=cfg))
        rates=[a*b for a,b in zip(sensitivity,gas["E_3"],strict=True)]
        assert 0<=max(rates)<=factor*max(gas["E_3"])
        yield dict(step=k,dt=dt,unshielded=max(dose),shell=dose.index(max(dose))+1,
                   centre=dose[0],cumulative=max(total),cumulative_shell=total.index(max(total))+1,
                   endpoint_rate=max(rates),endpoint_shell=rates.index(max(rates))+1,
                   centre_rate=rates[0])
        old,start=gas,t


def weak_field(span,results):
    """Strict vs guarded prediction on the 11 shared physical intervals."""
    strict=SERIES/"through210/native/trial"
    first=SERIES/"through200"
    guard=span/"parent/d1"
    cfg=checkpoint_config(native(first,199)[0])
    assert audit_solver(cfg["solver"],strict,strict)
    results["exposure"].extend(dict(run="strict",**r) for r in
        exposure(first,strict,range(200,211)))
    cumulative=[0.]*100
    limits=cfg["solver"]
    for prior,trial,steps in ((first,guard,range(200,203)),(guard,span/"d1",range(203,211))):
        decisions=rows(trial/"decisions.csv")
        results["exposure"].extend(dict(run="guard",**r) for r in
            exposure(prior,trial,steps,total=cumulative))
        for k in steps:
            # The guard inherits the same physics, tables, schedule and
            # native solver sources. Enumerate the only driver differences.
            predicted=expected_from_strict(strict,k)
            current=contract(trial,k,False)
            budget=current.pop("lw_budget")  # checked separately by verify_lw_span
            assert predicted==current
            # Only the additional predictor allowances vary in this test.
            log=[r for r in decisions if int(r["step"])==k]
            assert all(r["accepted"]=="true" for r in log)
            incident=max((float(r["exposure"]) for r in log),default=0.)
            assert max(incident,budget["dose"])<=limits["h2_coupling_tol"]/10
            assert max(budget["energy"])<=limits["newton_tol"]/10
            results["guard"].append(dict(step=k,shortened=len(log),exposure=incident,
                cumulative_correction=budget["dose"],cumulative_energy=max(budget["energy"])))
            for r in compare(strict,k,trial,k):
                r.update(reference_run="strict",trial_run="guard")
                results["profiles"].append(r)
        for name,mode in (("strict",strict),("guard",trial)):
            records={int(r["step"]):r for r in rows(mode/"steps.csv")}
            for r in costs(mode,steps):
                row=records[r["step"]]
                warm=r["step"] not in (200,203)
                assert not warm or float(r["compile"])==0
                results["prediction"].append(dict(run=name,warm=warm,
                    dt=row["dt"],imbalance=row["imbalance"],**r))
    data=results["prediction"]
    def blocks(name):
        return sum(r["blocks"] for r in data if r["run"]==name)
    assert blocks("strict")-blocks("guard")==sum(r["shortened"] for r in results["guard"])


def expected_from_strict(strict,k):
    base=contract(strict,k,False)
    assert base["trial"].pop("last_step")==210
    assert base["methods"].pop("native_lw_window.jl")==digest(SCRIPTS/"native_lw_window.jl")
    for file in ("lw_predictor_guard.jl","lw_stage_energy.jl","lw_budget_restart.jl"):
        base["methods"][file]=digest(SCRIPTS/file)
    base["trial"].update(lw_stage_energy=True,lw_prediction_dose=True,lw_budget_source=dict(
        depth=1,driver=digest(SCRIPTS/"lw_line_depth.jl"),predictor=digest(SCRIPTS/"h2_depth.jl")))
    return base


def ceiling(work,err,cauchy):
    # Independent reconstruction of the existing TR-BDF2 growth ceiling
    # on successful attempts. An error retry changes the PI estimate.
    assert 0 < err <= 1.2
    high = max(1. if err < .5 else .75, 16/max(16,work))
    if cauchy:
        return 1.2 if err < .15 or (work <= 10 and err < .25) else high
    if work >= 16:
        return 1.35 if err < .15 else high
    if work >= 11:
        return 1.35 if err < .15 else 1.05
    return 1.5 if work <= 6 or err < .15 else 1.2


def split_attempts(run):
    """Resolve completed TR and BDF stages before accounting for time rejection."""
    trace=iter(enumerate(rows(run/"depth.csv"),1))
    groups={}
    for attempt in rows(run/"attempts.csv"):
        k=attempt["step"]
        stages=[]
        for theta in ("0.5","1.0"):
            while True:
                i,r=next(trace)
                assert r["step"]==k and r["theta"]==theta
                if not stages and r["iteration"]=="1":
                    first=i
                if r["accepted"]=="true":
                    stages.append(r)
                    break
        e=float(attempt["err"])
        assert 0<e<math.inf and float(attempt["limit"])==1.2
        groups.setdefault(k,[]).append(dict(**attempt,first=first,last=i,solves=i-first+1,
            niters=sum(int(r["newton"]) for r in stages),
            gmres=sum(int(r["gmres"]) for r in stages),accepted=e<=1.2,
            balance=max(float(r[key]) for r in stages for key in ("thermal","relative"))))
    assert next(trace,None) is None
    for k,row,restart in zip(groups,rows(run/"steps.csv"),rows(run/"restart.csv"),strict=True):
        attempts=groups[k]
        final=attempts[-1]
        assert k==row["step"]==restart["step"]
        assert final["accepted"] and not any(a["accepted"] for a in attempts[:-1])
        assert final["dt"]==row["dt"] and final["err"]==row["err_est"]
        assert final["balance"]==float(row["balance"]) and final["niters"]==int(row["niters"])
        assert sum(a["gmres"] for a in attempts)==int(row["gmres"])
        assert sum(a["solves"]+2 for a in attempts)==int(restart["transfers"])+int(restart["reuses"])
        assert int(restart["error_rejections"])==len(attempts)-1 and restart["newton_rejections"]=="0"
    return groups


def controller(parent,run,steps,policy,targets,stages,groups):
    before={}
    native(parent,steps[0]-1,controller=before)
    previous=before["time"],before["time_lo"]
    trace=rows(run/"depth.csv")
    goals=iter(targets)
    goal=next(goals)
    for k,row,restart,record in zip(steps,rows(run/"steps.csv"),rows(run/"restart.csv"),
            rows(run/"controller.csv"),strict=True):
        assert all(int(r["step"])==k for r in (row,restart,record))
        attempts=groups[str(k)]
        last=attempts[-1]
        after={}
        _,t,_=native(run,k,controller=after)
        dt,e=float(row["dt"]),float(row["err_est"])
        assert previous<t<=goal and t==clock_after(previous,dt)
        assert after["dt"]==after["dt_prev"]==dt and after["err_prev"]==e
        assert after["n_accept"]==before["n_accept"]+1 and after["be_fallback_left"]==0
        assert after["n_reject_err"]==before["n_reject_err"]+len(attempts)-1
        assert before["n_reject_newton"]==after["n_reject_newton"]
        assert float(record["prior"])==before["dt_next"]
        cap=float(record["cap"])
        assert float(attempts[0]["dt"])==min(before["dt_next"],cap)
        for a,b in zip(attempts,attempts[1:]):
            retry=float(a["dt"])*max(.2,min(.7,.8*float(a["err"])**(-.5)))
            assert math.isclose(retry,float(b["dt"]),rel_tol=4*math.ulp(1.))
        assert math.isclose(cap,math.fsum([*goal,-previous[0],-previous[1]]),rel_tol=2*math.ulp(1.))
        pair=[s for s in stages if int(s["step"])==k]
        assert len(pair)==2
        total=max(int(s["newton"]) for s in pair)
        refresh=max(s["solves"] for s in pair)
        gas=max(int(s["niters"]) for s in trace[last["first"]-1:last["last"]])
        used=max(gas,refresh) if policy=="peak" else total
        for key,value in zip(("total","gas","refresh","used"),(total,gas,refresh,used)):
            assert int(record[key])==value
        assert record["cauchy"] in ("true","false")
        maximum=ceiling(used,e,record["cauchy"]=="true")
        if dt<=1.001*before["dt_prev"]:
            maximum=min(1.2,maximum)
        assert float(record["ceiling"])==maximum
        estimate=.9*e**(-.55)*before["err_prev"]**.2 if len(attempts)==1 else .9*e**(-.5)
        factor=float(record["factor"])
        # The implementations of pow can differ by an ulp in each factor.
        assert math.isclose(factor,min(maximum,max(.5,estimate)),rel_tol=4*math.ulp(1.))
        assert record["limiter"]=="controller"
        assert dt*factor==after["dt_next"]==float(record["next"])==float(restart["dt_next"])
        yield dict(step=k,dt=dt,shortened=cap<before["dt_next"],rejected=len(attempts)-1,total=total,gas=gas,
                   refresh=refresh,used=used,error=e,estimate=estimate,ceiling=maximum,
                   factor=factor,next_dt=after["dt_next"])
        previous,before=t,after
        if t==goal:
            goal=next(goals,None)
    assert goal is None


def compare(reference,i,trial,j,*,exact=False):
    a,t,x=native(reference,i)
    b,u,y=native(trial,j)
    assert a==b and t==u and x.keys()==y.keys() and x["r"]==y["r"]
    if exact:
        assert x==y
        assert contract(reference,i,False)["lw_budget"]==contract(trial,j,False)["lw_budget"]
        paths=[p/f"checkpoint-{k}/stream.h5" for p,k in ((reference,i),(trial,j))]
        for key in ("angular_sha256","bath","h","q","χ","step"):
            subprocess.run(["h5diff","-q",*paths,key,key],check=True)
        subprocess.run(["h5diff","-q",reference/f"step-{i}.h5",trial/f"step-{j}.h5"],check=True)
    result=[]
    for row in field_errors(x,y,i,1):
        del row["depth"]
        result.append(dict(reference_run=reference.name,trial_run=trial.name,trial_step=j,**row))
    return result


def totals(name,data,attempts=()):
    def total(key,table=data):
        return math.fsum(float(r[key]) for r in table)
    escape=total("escaped_erg")
    warm=data[1:]
    failed=[r for r in attempts if not r["accepted"]]
    return dict(run=name,first=data[0]["step"],last=data[-1]["step"],elapsed_s=total("dt"),
        rejected=len(failed),rejected_newton=int(total("niters",failed)),rejected_gmres=int(total("gmres",failed)),
        **{key:int(total(key)) for key in ("niters","gmres","joint","calls","transfers","blocks")},
        max_error=max(float(r["error"]) for r in data),
        max_balance=max(float(r["balance"]) for r in data),escaped_erg=escape,
        absolute=sum(abs(float(r["imbalance"])) for r in data)/escape,
        remainder=sum(abs(float(r["remainder_erg"])) for r in data)/escape,
        peak_rss=max(int(r["rss"]) for r in data),wall_s=total("time"),warm_steps=len(warm),
        warm_s=total("time",warm),compile_warm_s=total("compile",warm),
        warm_bytes=int(total("bytes",warm)))


def check_case(span,root,name,results):
    ref=span/"d1"
    parent=span/"parent/d1" if name=="early" else ref
    start,end,policy=(202,213,"peak") if name=="early" else (212,216,name)
    run=root/name
    data=rows(run/"steps.csv")
    steps=range(start+1,start+1+len(data))
    base=contract(parent,start,False)
    prior=base.pop("lw_budget")
    carry=contract(span/"parent/d1",202,False)["lw_budget"] if start>202 else None
    assert prior==accumulated(parent,start,prior=carry)
    assert base["trial"]["lw_budget_source"]["depth"]==1
    for file in ("lw_work_control.jl","cloud_refinement.jl"):
        base["methods"][file]=digest(SCRIPTS/file)
    base["trial"]["work"]=dict(policy=policy,target=end,reference=digest(ref/"steps.csv"),
        source=digest(parent/f"checkpoint-{start}/stream.h5"))
    tables={key:[] for key in ("work","stages","centre","infrared","allowances")}
    groups=split_attempts(run)
    audit_leg(1,parent,run,run,steps,tables,base,prior,attempts=groups)
    tables["attempts"]=[a for group in groups.values() for a in group]
    original=[r for r in rows(ref/"steps.csv") if start<int(r["step"])<=end]
    assert original[0]==data[0]
    assert clock(original[-1])==clock(data[-1])
    compare(ref,start+1,run,start+1,exact=True)
    targets=[clock(original[-1])]
    if policy=="sum":
        assert data==original
        for k in steps[1:]:
            compare(ref,k,run,k,exact=True)
    if policy=="half":
        targets=[clock(original[0])]
        for row in original[1:]:
            for _ in range(2):
                targets.append(clock_after(targets[-1],float(row["dt"])/2))
            assert targets[-1]==clock(row)
        assert [clock(r) for r in data]==targets
    tables["controller"]=list(controller(parent,run,steps,policy,targets,tables["stages"],groups))
    tables["exposure"]=list(exposure(parent,run,steps))
    results["summary"].append(totals(name,tables["work"],tables["attempts"]))
    for key,table in tables.items():
        results[key].extend(dict(run=name,**r) for r in table)
    return steps[-1]


def check(span,root,out):
    results={key:[] for key in ("work","stages","centre","infrared","allowances","exposure","prediction",
                                "controller","summary","profiles","guard","attempts")}
    last={name:check_case(span,root,name,results) for name in ("sum","peak","half","early")}
    baseline=[r for r in rows(span/"results/work.csv") if r["depth"]=="1" and int(r["step"])<=213]
    results["summary"].append(totals("d1",baseline))
    weak_field(span,results)
    for name,parent,run,steps in (
        ("d1",span/"parent/d1",span/"d1",range(203,214)),
        ("pulse",None,SERIES/"through210/pulse/full",range(171,172))):
        results["exposure"].extend(dict(run=name,**r) for r in
            exposure(parent,run,steps,pulse=name=="pulse"))
    for a,b in (("half","sum"),("half","peak"),("sum","peak")):
        results["profiles"].extend(compare(root/a,last[a],root/b,last[b]))
    results["profiles"].extend(compare(span/"d1",213,root/"early",last["early"]))
    out.mkdir()
    for name,table in results.items():
        save(out/(name+".csv"),table)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected VERIFIED_SPAN RUNS NEW_OUT")
    check(*map(Path,sys.argv[1:]))
