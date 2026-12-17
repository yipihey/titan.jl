"""Verify an autonomous moving cloud using only its starting profile and physical inputs."""
import csv
from itertools import accumulate
import math
from pathlib import Path
import sys
import tomllib

from cloud_prefix import valid_advance
from check_ion_dynamics import tractions
from check_ion_early import BASE, mixed_contract, snapshot, track
from check_ion_reversal import checkpoint,digest
from check_ion_paired import Replay
from check_ion_radhydro import EPS,band,case,initial_inventory,records,save
from check_ion_approach import lw_cost

# Same mass as the prior fixed-clock study. It only enters reported quantities.
MARK=3.3602668371598e27


def controls(old,new,mass,hydro):
    """Instantaneous predictor and actual full-step change, independently in cgs."""
    x=u=0.
    rapid=(0.,0)
    largest=(0.,"steady",0)
    for k,(a,b,m) in enumerate(zip(old,new,mass,strict=True),1):
        y,v=a["r"],a["u"]
        lo,hi,div,_=tractions(hydro,x,y,u,v,a["rho"],outer=k==len(old))
        heat=lo*u-hi*v
        rate=abs(div)+heat*a["rho"]/(m*a["pressure"])
        if rate>rapid[0]:
            rapid=rate,k
        work=(abs(b["dv"])*((a["pressure"]+b["pressure"])/2)+b["heat"]/m)/(a["pressure"]/a["rho"])
        for key,value in (("work",work),("density",abs(math.log(b["rho"]/a["rho"]))),
                          ("pressure",abs(math.log(b["pressure"]/a["pressure"]))),
                          ("temperature",abs(math.log(b["T"]/a["T"])))):
            if value>largest[0]:
                largest=value,key,k
        x,u=y,v
    return rapid,largest


def read_clock(folder):
    with (folder/"clock.csv").open() as f:
        row,=csv.DictReader(f)
    return {k:v if k in ("accepted","kind") else float(v) for k,v in row.items()}


def source_data(source,boundary,start):
    _,contract=mixed_contract(200)
    snap=snapshot(source/f"checkpoint-{start}",contract)
    group,rate=band(snap.config["radiation"]["edges_ev"])
    assert group==3 and snap.config["hydro"]["cq1"]==0
    halo=tomllib.loads(boundary.read_text())["ext_halo"]
    return snap.state,snap.config,halo,rate


def verify(folder,source,boundary,limit,stop=None,*,start=260,refine=None,observe=None):
    initial,cfg,halo,rate=source_data(source,boundary,start)
    inventory=initial_inventory
    if refine is not None:
        initial,inventory=refine(initial)
    expected=dict(source_contract=digest(BASE/"contract.toml"),boundary=digest(boundary),
                  inputs=[digest(source/f"checkpoint-{start}"/"stream.h5")],start=start,limit=limit)
    return verify_history(folder,stop,initial,cfg,halo,rate,expected,inventory,observe)


def verify_history(folder,stop,initial,cfg,halo,rate,expected,inventory,observe=None,*,
                   targets=None,measure=controls,branch=None):
    """Replay a moving trajectory against a separately pinned initial state."""
    limit=expected["limit"]
    if stop is None:
        stop=len(list(folder.glob("step-*")))
    assert stop>0
    if branch is not None:
        first,updated=branch
        assert 1<first<=stop and updated["limit"]==limit
        assert updated["allowance"]==expected["allowance"]
        assert updated["branch"]==dict(step=first-1,sha256=digest(
            folder/f"step-{first-1}/checkpoint/state.toml"))
    steps=tuple(folder/f"step-{j}" for j in range(1,stop+1))
    headers=list(map(read_clock,steps))
    data={0:(initial,0.)}
    for j,h in enumerate(headers):
        data[j+1]=None,h["dt"]
    labels=[(j,1,1) for j in range(stop)]
    replay=Replay(rate)
    prior=(0.,0.)
    previous_rate=0.
    contract=None
    powers=records(steps,"power")
    rejected=[]
    front=[]
    stops=(headers[0]["target"],) if targets is None else tuple(targets)
    assert stops and all(a<b<math.inf for a,b in zip((0.,)+stops,stops))
    index=0
    target=stops[index]
    def inspect(s,old,new,mass,field,held):
        nonlocal prior,previous_rate,contract,index,target
        j=s["n"]
        h=headers[j]
        dt=s["dt"]
        if prior==(target,0.):
            index+=1
            assert index<len(stops)
            target=stops[index]
        assert h["n"]==j and h["accepted"]=="true" and h["target"]==target
        assert h["attempt"].is_integer() and h["attempt"]>=1
        rapid,largest=measure(old,new,mass,cfg["hydro"])
        assert rapid[1]==h["estimated_shell"] and math.isclose(
            h["estimate"],rapid[0],rel_tol=64*EPS),(j,rapid,h)
        assert largest[1:]==(h["kind"],h["zone"]) and math.isclose(
            largest[0],h["peak"],rel_tol=8*EPS),(j,largest,h)
        assert h["peak"]<=limit and 0<dt<math.inf
        remaining=math.fsum((target,-prior[0],-prior[1]))
        fastest=max(h["estimate"],previous_rate)
        proposed=min(remaining,limit/math.sqrt(2)/fastest if fastest else math.inf)
        for attempt in range(1,int(h["attempt"])):
            failed=folder/f"rejected-{j+1}-{attempt}"
            assert not (failed/"checkpoint").exists()
            if (failed/"clock.csv").is_file():
                bad=read_clock(failed)
                assert bad["accepted"]=="false" and bad["peak"]>limit and bad["dt"]==proposed
                assert (bad["n"],bad["attempt"])==(j,attempt)
                reason=bad["kind"]
            else:
                with (failed/"failure.csv").open() as file:
                    bad,=csv.DictReader(file)
                assert int(bad["n"])==j and float(bad["dt"])==proposed
                reason=bad["reason"]
                assert reason in ("limit","stalled")
                last=list(records(failed,"newton"))[-1]
                assert all(last[key]==float(bad[key]) for key in ("n","dt","row","k","score"))
            rejected.append(dict(step=j+1,attempt=attempt,dt=proposed,reason=reason))
            proposed/=2
        assert dt==proposed,(j,dt,proposed)
        current=h["time"],h["time_lo"]
        assert valid_advance(prior,current,dt) and current<=(target,0.)
        previous_rate=h["peak"]/dt
        prior=current
        point=steps[j]/"checkpoint"
        meta=tomllib.loads((point/"latest.toml").read_text())
        if contract is None:
            contract=meta["contract"]
            assert all(contract[k]==v for k,v in expected.items())
        if branch is not None and j+1==first:
            contract=updated
        assert meta["contract"]==contract
        for _ in range(s["passes"]):
            lines=[next(powers) for _ in new]
        stored=[a["outer"]-a["inner"] for a in lines]
        checkpoint(point,dict(i=j+1,dt=dt),new,field,mass,stored,
                   clock=dict(time=current[0],time_lo=current[1],rate=previous_rate))
        r=[0.]+[a["r"] for a in new]
        v=[0.]+[a["u"] for a in new]
        enclosed=list(accumulate(mass,initial=0.))
        radius,speed=track(dict(m=enclosed,r=r,u=v,rho=[a["rho"] for a in new]),MARK)
        s.update(step=j+1,time=current[0],time_lo=current[1],attempt=int(h["attempt"]),
                 change=h["peak"],criterion=h["kind"],zone=int(h["zone"]),
                 rho=new[0]["rho"],h2=new[0]["h2"],mass_radius=radius,mass_velocity=speed)
        for k,b in enumerate(new,1):
            front.append(dict(step=j+1,time=current[0],k=k,mass=enclosed[k],r=b["r"],u=b["u"],
                              T=b["T"],rho=b["rho"],pressure=b["pressure"],h2=b["h2"],mp=b["mp"],
                              **replay.gains[k][-1],**replay.losses[k][-1]))
        if observe is not None:
            observe(s,old,new,mass,halo,front[-len(new):])
    allowance=expected.get("allowance",0.)
    history,_,used=case(steps,0,1,data,cfg,halo,rate,allowance,schedule=labels,inspect=inspect,
                        precise=True,replay_work=replay,inventory=inventory)
    assert (allowance or not used) and next(powers,None) is None
    assert contract.get("allowance",0.)==allowance
    if targets is not None:
        assert index==len(stops)-1 and prior==(target,0.)
    costs=[dict(**key,**val) for key,val in lw_cost(steps,allowance=allowance)]
    assert sum(s["work"] for s in history)==sum(x["corrections"] for x in costs)
    # A live writer may already be retrying a later, unpublished step.
    expected={f"rejected-{r['step']}-{r['attempt']}" for r in rejected}
    assert {p.name for p in folder.glob("rejected-*") if int(p.name.split("-")[1])<=stop}==expected
    return history,front,costs,rejected,target


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected RUN SOURCE BOUNDARY LIMIT NEW_OUT")
    run,source,boundary,limit,out=sys.argv[1:]
    steps,front,costs,rejected,target=verify(Path(run),Path(source),Path(boundary),float(limit))
    assert (steps[-1]["time"],steps[-1]["time_lo"])==(target,0.)
    out=Path(out)
    out.mkdir()
    for name,rows in (("steps",steps),("shells",front),("cost",costs),("rejected",rejected)):
        if rows:
            save(out/(name+".csv"),rows)
