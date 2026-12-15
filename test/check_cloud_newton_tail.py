"""Reconcile the Run 63 paired replay with the solver and both stage ledgers."""
import math
from pathlib import Path
import sys
import tomllib
from collections import Counter

from check_radiation_trace import rows,save
from cloud_prefix import attributes,clock_after,history,pinned_provenance
from cloud_retry_cost import audit,failure_rows,flag
from compare_cloud_states import compare,read
from refinement_cost import counts


def material(root,folder,stages):
    cfg=tomllib.loads((root/"config.toml").read_text())
    assert cfg["radiation"]["ngroups"]==6 and cfg["radiation"]["edges_ev"][1:3]==[11.2,13.58993546844375]
    tol=cfg["solver"]["newton_tol"]
    iterations=rows(folder/"iterations.csv")
    linear=rows(folder/"linear.csv")
    exits=iter(rows(folder/"exits.csv"))
    gas=iter(rows(folder/"gas.csv"))
    solves=rows(folder/"solves.csv")
    for stage in stages:
        for i in range(stage["first"],stage["last"]+1):
            r=solves[i-1]
            assert (int(r["solve"]),int(r["step"]))==(i,stage["step"])
            n=int(r["niters"])
            starts=[x for x in iterations if int(x["solve"])==i]
            calls=[x for x in linear if int(x["solve"])==i]
            # A failed reuse can be followed by fresh assembly at the same
            # iterate. Count the final linearization of each iteration once.
            assert all((a["reuse"]=="1" and b["reuse"]=="0") if a["iteration"]==b["iteration"]
                       else int(a["iteration"])<int(b["iteration"]) for a,b in zip(starts,starts[1:]))
            starts=list({x["iteration"]:x for x in starts}.values())
            assert [int(x["iteration"]) for x in starts]==list(range(1,n+1))
            assert all(0<=float(x["peak"])<math.inf for x in starts)
            accepted=flag(r,"converged")
            if accepted:
                e,g=next(exits),next(gas)
                for x in (e,g):
                    assert (x["step"],x["solve"],x["dt"],x["theta"])==(r["step"],r["solve"],r["stage_dt"],r["theta"])
                assert int(e["it"])==n and float(e["norm"])<=float(e["cap"])
                assert 0<=float(g["ratio"])<math.inf
            yield dict(step=stage["step"],attempt=stage["attempt"],stage=stage["stage"],
                       retained=stage["accepted"],solve=i,refresh=r["iteration"],
                       newton=n,cauchy=r["ncauchy"],gmres=r["gmres"],
                       missed=sum(not flag(x,"met") for x in calls),
                       energy3=sum(x["row"]=="10" for x in starts),
                       flux3=sum(x["row"]=="11" for x in starts),
                       below_tol=sum(float(x["peak"])<=tol for x in starts),
                       exit=e["branch"] if accepted else "failed",
                       gas_ratio=g["ratio"] if accepted else None)
    assert next(exits,None) is next(gas,None) is None


def shadow(root,pin,path,out,anchors):
    """Validate the fixed-cap screen and compare only at identical clocks."""
    steps=[k for a in anchors for k in (a,a+1)]
    pinned_provenance(root,pin,sorted({k for a in anchors for k in (a-1,a,a+1)}))
    def ledger(file):
        return history(root/file,((k,None) for k in range(1,max(steps)+1)))[1]
    solver=ledger("solver.csv")
    energy=ledger("conservation.csv")
    data=rows(path/"steps.csv")
    events=rows(path/"events.csv") if (path/"events.csv").exists() else []
    changes=Counter((int(r["step"]),flag(r,"trial")) for r in events)
    tol=tomllib.loads((root/"config.toml").read_text())["solver"]["newton_tol"]
    for r in events:
        scale=float(r["scale"])
        norm=float(r["weight"])*abs(float(r["residual"]))/(scale if scale>0 else 1.)
        assert 0.05*tol==float(r["fixed_cap"])<norm<=float(r["cap"])
    for r in data:
        assert changes.pop((int(r["step"]),flag(r,"trial")),0)==int(r["differences"])
    assert not changes
    controls=[r for r in data if not flag(r,"trial")]
    for k,r in zip(steps,controls,strict=True):
        assert int(r["step"])==k and flag(r,"exact") and not flag(r,"trial")
        assert int(r["checked"])>0
        s,b=solver[k-1],energy[k-1]
        for key,source in (("time","time_s"),("time_lo","time_lo_s"),("dt_used","dt_s"),
                           ("err_est","error_estimate"),("niters","newton"),("gmres","gmres"),
                           ("rejected_newton","rejected_newton"),("rejected_error","rejected_error")):
            assert float(r[key])==float(s[source])
        # The first step of a cold pair recomputes one cached field.
        cold=int(k in anchors)
        assert int(r["transfers"])==int(s["h2_transfers"])+cold
        assert int(r["reuses"])==int(s["h2_reuses"])-cold
        assert float(r["imbalance"])==float(b["imbalance"])
        assert float(r["escaped_erg"])==float(b["h2_escaped_erg"])
    def archived(k):
        return root/"ck"/f"ck_{k:09d}.h5"
    pairs={k for k,r in zip(steps,controls) if int(r["differences"])}
    runs=iter(r for r in data if flag(r,"trial"))
    profiles=[]
    for a in anchors:
        if not pairs.intersection((a,a+1)):
            continue
        prev=archived(a-1)
        for k in (a,a+1):
            r=next(runs)
            assert int(r["step"])==k and int(r["checked"])>0
            ref=archived(k)
            trial=ref if flag(r,"exact") else path/f"trial-{k}.h5"
            cfg,t,_=read(prev,precise=True)
            other,end,state=read(trial,precise=True)
            assert cfg==other and end==(float(r["time"]),float(r["time_lo"]))
            assert end==clock_after(t,float(r["dt_used"]))
            assert float(attributes(prev,"/meta/dt_next")[0])==float(r["proposal"])
            assert min(state["rho"])>0 and min(state["T"])>0 and min(state["E"])>=0
            assert tuple(b-c for b,c in zip(counts(trial),counts(prev),strict=True))==(
                1,int(r["rejected_newton"]),int(r["rejected_error"]))
            if trial!=ref and read(ref,precise=True)[1]==end:
                profiles.extend(dict(step=k,**d) for d in compare(ref,trial))
            prev=trial
    assert next(runs,None) is None
    if profiles:
        save(out,profiles)


def check(root,pin,trace,out,anchors):
    stages,failures,work=[],[],[]
    for k in anchors:
        folder=trace/str(k)
        pair=audit(root,pin,folder,k,detail=True)
        stages.extend(pair)
        failures.extend(failure_rows(folder,pair))
        work.extend(material(root,folder,pair))
    out.mkdir()
    save(out/"stages.csv",stages)
    save(out/"material.csv",work)
    if failures:
        save(out/"failures.csv",failures)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<6:
        raise RuntimeError("Expected RUN PIN TRACE OUTPUT ANCHOR... with assertions")
    if sys.argv[1]=="--shadow":
        shadow(*map(Path,sys.argv[2:6]),list(map(int,sys.argv[6:])))
    else:
        check(*map(Path,sys.argv[1:5]),list(map(int,sys.argv[5:])))
