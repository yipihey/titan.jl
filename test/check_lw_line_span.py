"""Compare two independent continuations from the Run 66 line trials."""
from decimal import localcontext
import math
from pathlib import Path
import sys

from check_guarded_lw import checkpoint_config, clock, contract, costs, native, permissions, rows, save
from check_integrated_lw import accumulated
from check_ir_coupled import Emission, clock_after, fields, shell_volume, stage
from check_lw_line_depth import closure, field_errors, step_work
from check_lw_native import audit_solver
from check_lw_stage_energy import inspect

SERIES=Path(__file__).resolve().parents[1]/"docs/verification/z19-ion-secant/characteristics/coupled/restart"
LINES=SERIES.parents[3]/"lw-predictor/stage/lines"


def controller(run,parent,depth,stages):
    """Reconstruct the proposal only in the observed high-work regime."""
    prior=rows(parent/"steps.csv")[-1]
    counts=iter(stages)
    history=rows(run/"depth.csv")
    for step,record in zip(rows(run/"steps.csv"),rows(run/"restart.csv"),strict=True):
        assert step["step"]==record["step"] and int(step["step"])==int(prior["step"])+1
        assert record["newton_rejections"]==record["error_rejections"]=="0"
        pair=next(counts),next(counts)
        assert all(r["step"]==step["step"] for r in pair)
        peak=max(int(a["newton"]) for a in pair)
        solves=[int(a["niters"]) for a in history if a["step"]==step["step"]]
        assert sum(solves)==int(step["niters"])
        e,old=float(step["err_est"]),float(prior["err_est"])
        # Here the Cauchy and ordinary paths have the same work cap.
        assert peak>=16 and 0.25<=e<=1.2 and old>0
        proposal=0.9*e**(-0.55)*old**0.2
        cap=min(1.,max(16/peak,1. if e<0.5 else 0.75))
        dt=float(step["dt"])
        suggested=dt*min(cap,max(0.5,proposal))
        actual=float(record["dt_next"])
        # The active work cap uses only Float64 arithmetic. It is
        # independent of differences in the power function across libm.
        assert proposal>cap and suggested==actual
        yield dict(depth=depth,step=step["step"],dt=dt,peak=peak,max_single=max(solves),error=e,
                   estimate=proposal,cap=cap,next_dt=actual)
        prior=step
    assert next(counts,None) is None


def totals(table,steps):
    # Every row contributes to the scientific totals. Keep cold
    # timings out of the separate warmed wall and allocation sums.
    for n in (1,2):
        data=[r for r in table if int(r["depth"])==n]
        assert [int(r["step"]) for r in data]==list(steps)
        warm=[r for r in data if int(r["step"]) not in (200,203)]
        def total(key,records=data,*,absolute=False):
            f=abs if absolute else float
            return math.fsum(f(float(r[key])) for r in records)
        escape=total("escaped_erg")
        yield dict(first=steps[0],last=steps[-1],depth=n,seconds=total("dt"),
                   **{key:int(total(key)) for key in ("niters","gmres","joint","calls","transfers")},
                   escaped=escape,signed=total("imbalance")/escape,
                   absolute=total("imbalance",absolute=True)/escape,
                   remainder=total("remainder_erg",absolute=True)/escape,
                   max_balance=max(float(r["balance"]) for r in data),
                   peak_rss=max(int(r["rss"]) for r in data),
                   warm_steps=len(warm),wall_s=total("time",warm),compile_s=total("compile",warm),
                   allocated=int(total("bytes",warm)))


def at_turnover(root):
    """Separate solver drift over seven steps from one-step refinement."""
    archived=SERIES/"through210"
    cfg,target,base=native(archived,206)
    _,start,old=native(archived,205)
    ref=rows(archived/"refinement/profiles.csv")
    for depth in (1,2):
        leg=root/f"d{depth}"
        a,t,x=native(leg,205)
        b,u,y=native(leg,206)
        assert a==b==cfg and t==start and u==target
        assert x["r"]==y["r"]==base["r"]==old["r"]
        for diff in field_errors(base,y,206,depth):
            key=diff["field"]
            if key not in ("rho","T","x_chem_2"):
                continue
            halves,quarters=[r for r in ref if r["field"]==key]
            assert [(r["coarse"],r["fine"]) for r in (halves,quarters)]==[("1","2"),("2","4")]
            yield dict(**diff,delta=y[key][0]-x[key][0],original_delta=base[key][0]-old[key][0],
                       one_to_two=halves["max_abs"],two_to_four=quarters["max_abs"])

def check_leg(depth,parent,root,steps,results):
    start=steps[0]-1
    base=contract(parent,start,False)
    assert base["trial"]["lw_budget_source"]["depth"]==depth
    prior=base.pop("lw_budget")
    assert prior==accumulated(parent,start)
    audit_leg(depth,parent,root/f"d{depth}",root/"d1",steps,results,base,prior)


def audit_leg(depth,parent,run,reference,steps,results,base,prior,*,attempts=None):
    """Validate one continuation against an independently constructed contract."""
    start=steps[0]-1
    config,previous,state=native(parent,start)
    cfg=checkpoint_config(config)
    before=fields(parent/f"step-{start}.h5")
    r=state["r"]
    assert before["r"]==r
    v=[shell_volume(a,b) for a,b in zip(r[:-1],r[1:],strict=True)]
    bath=before["2/bath"]
    source=Emission(len(v))
    solve_dt=None if attempts is None else {(k,str(i)):float(a["dt"])
        for k,group in attempts.items() for a in group for i in range(a["first"],a["last"]+1)}
    early,decisions=permissions(run,cfg,initial_dose=prior["dose"],solve_dt=solve_dt)
    with localcontext() as ctx:
        ctx.prec=60
        audit=list(inspect(run,"span",cfg,initial_energy=prior["energy"],solve_dt=solve_dt))
    assert len(early)==len(decisions)==len(audit)
    results["allowances"].extend(dict(depth=depth,**item) for item in audit)
    assert audit_solver(cfg["solver"],reference,run,early=early,attempts=attempts)
    pairs=iter(closure(run,cfg["solver"],depth,attempts=attempts))
    for k,row,cost in zip(steps,rows(run/"steps.csv"),costs(run,steps,attempts=attempts),strict=True):
        assert int(row["step"])==k
        t=clock_after(previous,float(row["dt"]))
        conf,end,gas=native(run,k)
        assert conf==config and clock(row)==end==t
        expected=accumulated(run,k,prior=prior)
        assert contract(run,k,False)==dict(base,lw_budget=expected)
        pair=[next(pairs),next(pairs)]
        assert all(int(a["step"])==k for a in pair)
        results["stages"].extend(pair)
        results["work"].append(step_work(depth,row,cost,pair))
        data=fields(run/f"step-{k}.h5")
        for name,key in (("r","r"),("T","T"),("rho","rho"),("w","w"),("u","u"),
                         ("flux","F_1"),("xH2","x_chem_2")):
            assert gas[key]==data[name],(k,key)
        scalar,angular=before["2/scalar"],before["2/energy"]
        for i in (1,2):
            scalar,angular,ledger=stage(data,i,row,scalar,angular,v,bath,source,ray_rows=True)
            results["infrared"].append(dict(directions=depth,**ledger))
        assert scalar==[(e-bath)+lo for e,lo in zip(gas["E_1"],gas["ir_lo"],strict=True)]
        results["centre"].append(dict(depth=depth,step=k,time=t[0],time_lo=t[1],
            T=gas["T"][0],rho=gas["rho"][0],xH2=gas["x_chem_2"][0],
            dose=expected["dose"],energy=max(expected["energy"])))
        previous,before=t,data
    assert next(pairs,None) is None


def check(parent,root,out,steps):
    results={name:[] for name in ("allowances","work","stages","infrared","centre","profiles","controller")}
    for depth in (1,2):
        check_leg(depth,parent/f"d{depth}",root,steps,results)
        stages=[a for a in results["stages"] if a["depth"]==depth]
        results["controller"].extend(controller(root/f"d{depth}",parent/f"d{depth}",depth,stages))
    matched=[]
    for k in steps:
        a,t,x=native(root/"d1",k)
        b,u,y=native(root/"d2",k)
        assert a==b and x.keys()==y.keys() and x["r"]==y["r"]
        if t==u:
            matched.append(k)
            results["profiles"].extend(field_errors(x,y,k,2))
    assert results["profiles"]
    if 206 in steps:
        results["turnover"]=list(at_turnover(root))
    if steps[0]==203:
        assert matched==list(range(203,min(214,steps.stop)))
        at_equal_times=[r for r in results["work"] if r["step"] in matched]
        results["summary"]=list(totals(at_equal_times,matched))
        results["summary"]+=list(totals(rows(LINES/"work.csv")+at_equal_times,range(200,matched[-1]+1)))
        results["summary"]+=list(totals(results["work"],steps))
        combined=rows(LINES/"work.csv")+results["work"]
        results["summary"]+=list(totals(combined,range(200,steps[-1]+1)))
    out.mkdir()
    for name,table in results.items():
        save(out/(name+".csv"),table)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected PARENT PAIR NEW_OUT")
    check(*map(Path,sys.argv[1:]),range(203,217))
