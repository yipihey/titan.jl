"""Compare coupled control, whole-ray and archived solutions on identical clocks."""
from copy import deepcopy
import math
from pathlib import Path
import sys

from check_core_lw import PARENT
from check_core_lw import intervals as exposure
from check_core_motion import evaluate, reference, summarize
from check_hot_chemistry import inventories
from cloud_chemistry import CHANNELS
from check_ir_workspace import SCRIPTS, energy, stages
from check_ir_restart import check_errors, compare, digest, rows, save, selected
from check_ir_mixed_trial import mixed_contract
from check_lw_control import study
from check_lw_timing import measure
from check_scatter_window import clock
from pack_core_motion import pack


PARENT_HASH = "408ad9022441e6d7d451245506752be59d67f7081f9cedb0a21e9d9e65eee70c"
KERNEL = {
    "src/kinetics/H2Lines.jl": "d1af75db9f2c613493be8df52c3d31a01f3bd09863544d3016da645c3c012d67",
    "src/kinetics/H2Formal.jl": "0333910f7356e12a4d2ccca23e9cf5d6b5bead6e0c55800da4103405bc8ba255",
}


def contracts(ref=None):
    assert digest(PARENT/"checkpoint-291/stream.h5")==PARENT_HASH
    if ref is None:
        _,base=mixed_contract(291,restart=(200,PARENT),method="continuation")
    else:
        assert rows(ref/"steps.csv")==[selected(PARENT,"steps",292)]
        _,base=mixed_contract(291,ref,8,restart=(200,PARENT))
    trial=deepcopy(base)
    trial["ray_parent"]=PARENT_HASH
    trial["methods"]["ir_ray_trial.jl"]=digest(SCRIPTS/"ir_ray_trial.jl")
    for path,sha in KERNEL.items():
        assert trial["solver"][path]!=sha
        trial["solver"][path]=sha
    return base,trial


def matched(left,right,n,expected):
    a,b=compare(left,right,n,contracts=expected)
    energy(left,right,n)
    assert a["angular"]==b["angular"]
    return a,b


def check_restart(folder):
    """Cold restart before the three rejected H2 attempts, through recovery."""
    warm,cold=folder/"free",folder/"resumed"
    _,candidate=contracts()
    assert [int(x["step"]) for x in rows(cold/"steps.csv")]==list(range(294,298))
    # In this interval every attempt completes both stages and saves
    # five non-IR groups in all 100 shells. stages() verifies the indices
    # before removing the process-local call numbers.
    skip=sum(len(check_errors(warm,n)) for n in (292,293))*2*5*100
    observed=stages(cold)
    assert len(observed)==7*2*5*100 and observed==stages(warm)[skip:skip+len(observed)]
    parent=digest(warm/"checkpoint-293/stream.h5")
    for n in range(294,298):
        a,b=matched(warm,cold,n,(candidate,candidate))
        assert a["reuses"]-b["reuses"]==b["transfers"]-a["transfers"]==int(n==294)
        attempts=check_errors(cold,n)
        assert len(attempts)==1+int(n<=296)
        if n<=296:
            first=attempts[0]
            assert (first["family"],first["component"],first["index"])==("x","2","14")
        yield dict(step=n,parent=parent,attempts=len(attempts),dt=attempts[-1]["dt"],
                   warm_transfers=a["transfers"],cold_transfers=b["transfers"],
                   warm=a["checkpoint"],cold=b["checkpoint"],angular=b["angular"])


def check_pair(folder,archived,adaptive):
    if adaptive:
        label="adaptive"
        a,b=folder/"original",folder/"free"
        ref,last=None,303
    else:
        label="eight"
        a,b=folder/"control",folder/"trial"
        ref,last=folder/"ref",299
    base,trial=contracts(ref)
    steps=range(292,last+1)
    # This covers the full sequence of reported TR and BDF states,
    # including all failed attempts, without assuming two calls per step.
    for table in ("steps","work","errors","radiation_budget","stages"):
        assert (a/f"{table}.csv").read_bytes()==(b/f"{table}.csv").read_bytes(),table
    if not adaptive:
        assert (a/"stages.csv").read_bytes()==(archived/"stages.csv").read_bytes()
    assert [int(x["step"]) for x in rows(a/"steps.csv")]==list(steps)
    records=[]
    for n in steps:
        # 292 was already computed adaptively before this experiment.
        # Cold restart loses a cache hit but has to recover its exact state.
        if not adaptive or n==292:
            matched(PARENT if adaptive else archived,a,n,(base,base))
        left,right=matched(a,b,n,(base,trial))
        assert left["transfers"]==right["transfers"] and left["reuses"]==right["reuses"]
        start,end=(selected(path,"cost",n) for path in (a,b))
        x,y=map(float,(start["time"],end["time"]))
        r=selected(a,"steps",n)
        records.append(dict(schedule=label,step=n,dt=r["dt"],newton=r["niters"],gmres=r["gmres"],
                            transfers=left["transfers"],reuses=left["reuses"],
                            reference_s=x,candidate_s=y,saving=1-y/x,
                            reference=left["checkpoint"],candidate=right["checkpoint"],
                            angular=left["angular"]))
    estimates=[dict(schedule=label,**entry) for entry in study([a])]
    assert sum(e["accepted"] for e in estimates)==len(steps)
    timers=[]
    for path in (a,b):
        warm=measure(path.name,path,steps[1:],clock(selected(a,"steps",292)),include_retries=True)
        all_steps=measure(path.name,path,steps,clock(selected(PARENT,"steps",291)),include_retries=True)
        assert all_steps["elapsed_s"]>warm["elapsed_s"]
        timers.append(dict(schedule=label,**warm,cold_total_s=all_steps["elapsed_s"],
                           total_duration_s=all_steps["duration_s"]))
    for key in ("duration_s","total_duration_s","newton","gmres","ir_calls","transfers","reuses",
                "newton_rejections","error_rejections","escaped_erg"):
        assert timers[0][key]==timers[1][key]
    assert math.fsum(r["candidate_s"] for r in records[1:])==timers[1]["elapsed_s"]
    return records,estimates,timers


def molecular_budget(folder,history):
    """Resolve the cancellation between H2 channels in the limiting shell."""
    targets=[r for r in rows(folder/"chemistry/species.csv") if r["k"]=="14"]
    for raw,(score,cells) in zip(targets,history,strict=True):
        r={k:float(v) for k,v in raw.items()}
        n=score["step"]
        shell=cells[13]
        assert r["step"]==n and shell["zone"]==14
        net=0.5*r["nH_tot"]*r["dxdt"]
        total=math.fsum(abs(r[k]) for k in CHANNELS)
        assert total>0 and abs(net-math.fsum(r[k] for k in CHANNELS))<=8*math.ulp(total)
        yield dict(step=n,dt=score["dt"],T=r["T"],rho=r["rho"],
                   fraction=2*r["nH2"]/r["nH_tot"],dlog_h2=shell["dlog_h2"],
                   temperature_in_range=shell["valid"],exposure=shell["direct"],
                   net=net,absolute_sum=total,signed_fraction=net/total,
                   **{k:r[k] for k in CHANNELS})


def lw_feedback(folder,history):
    """Compare direct LW chemistry and continuum sensitivity in each fixed shell."""
    species=iter(rows(folder/"chemistry/species.csv"))
    samples={}
    for score,cells in history:
        for cell in cells:
            s=next(species)
            k=cell["zone"]
            assert (int(s["step"]),int(s["k"]))==(score["step"],k)
            # x2 counts hydrogen nuclei. At fixed material the reverse
            # term is independent of E, so the lag error uses only loss.
            x2=2*float(s["nH2"])/float(s["nH_tot"])
            net=2*float(s["lw"])/float(s["nH_tot"])*score["dt"]
            loss=x2*cell["direct"]
            # The inverse contribution inferred from the signed channel
            # can cancel to the rounding scale of the independent loss.
            assert 0<=x2<=1 and loss+net>=-32*math.ulp(loss)
            samples.setdefault(k,[]).append(dict(
                step=score["step"],valid=cell["valid"],loss=loss,net=net,
                lag=x2*cell["held"],log_lag=cell["held"],energy=cell["absorption"]))
    assert next(species,None) is None and len(samples)==100
    for k,series in samples.items():
        assert len(series)==len(history)
        for label,subset in (("all",series),("in_range",[s for s in series if s["valid"]])):
            if not subset:
                continue
            peak=max(subset,key=lambda s:s["energy"])
            yield dict(shell=k,window=label,steps=len(subset),
                       loss=math.fsum(s["loss"] for s in subset),
                       abs_net=math.fsum(abs(s["net"]) for s in subset),
                       abs_lag=math.fsum(s["lag"] for s in subset),
                       abs_log_lag=math.fsum(s["log_lag"] for s in subset),
                       peak_step=peak["step"],peak_energy=peak["energy"],
                       lag_at_peak=peak["lag"])


def verify(folder,archived,out,root,view):
    pairs=[check_pair(folder,archived,adaptive) for adaptive in (False,True)]
    out.mkdir()
    for name,groups in zip(("steps","attempts","timing"),zip(*pairs,strict=True),strict=True):
        save(out/f"{name}.csv",groups[0]+groups[1])
    save(out/"restart.csv",list(check_restart(folder)))
    count=len(pairs[1][0])
    series=evaluate(folder,count,reference(root),adaptive=True)
    save(out/"motion.csv",series)
    save(out/"impulse.csv",[summarize(series,None)])
    history=list(exposure(folder,count,adaptive=True))
    save(out/"lw.csv",[r for r,_ in history])
    ions={n:cells for n,_,_,cells in inventories(folder/"original",folder/"chemistry",200,292,303)}
    save(out/"ions.csv",[dict(step=n,shell=k,**cell)
                         for n,cells in ions.items() for k,cell in enumerate(cells,1)])
    save(out/"shell14.csv",list(molecular_budget(folder,history)))
    save(out/"lw-feedback.csv",list(lw_feedback(folder,history)))
    pack(folder,root,count,view,adaptive=True,inventories=ions)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected COUPLED ARCHIVED_X8 NEW_RESULTS CLOUD_ROOT NEW_VIEW")
    verify(*map(Path,sys.argv[1:]))
