"""Compare continuous matched-IR cloud runs at fixed central density.

Use --onset BASE TRIAL OUT POWER to include H2 and first surface crossings.
Both runs must bracket the same events. Only continuous fields at an
overlapping time are interpolated for the discrete surface diagnostic.
"""
from decimal import localcontext
from functools import lru_cache
import json
import math
from pathlib import Path
import shutil
import sys
import tomllib

from cloud_prefix import file_digest
from cloud_line_budget import budgets,summary
from cloud_ray_balance import balance, history, ray_grid
from cloud_spectrum import capture, checkpoint, check, difference, interpolate, pair, track
from compare_cloud_states import check_enabled, read, verify_same_start
from compare_projection_window import records, save
from check_spectrum_onset import compare as compare_support
from refinement_cost import stamp

PROBES = (415,460,490)
HELD = (475,500)


def snapshot(run,out,stop,power):
    capture(run,stop,power,out)
    for name in ("GMRES.jl","LWResponse.jl"):
        source=Path("source/src/solver")/name
        (out/source).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(run/source,out/source)
    for step in (*PROBES,*HELD):
        for i in (step-1,step):
            shutil.copyfile(checkpoint(run,i),checkpoint(out,i))


def validate(base,trial):
    for name in ("Manifest.toml","boundary.toml"):
        check(file_digest(base/name)==file_digest(trial/name),f"Different {name}")
    configs=[]
    for root in (base,trial):
        meta=json.loads((root/"provenance.json").read_text())
        check(meta["args"][:2]==["run","z19"] and not (root/"changes.patch").read_bytes(),
              "Need clean continuous z=19 starts")
        configs.append(tomllib.loads((root/"config.toml").read_text()))
    a,b=configs
    check_enabled(a,b,"radiation","reconstruct_ir")
    check(a["microphysics"]["h2_spectrum"]=="racppk" and a["radiation"]["transient_ir"]
          and a["radiation"]["matched_ir"] and a["solver"]["correct_thermal_groups"],
          "Wrong cloud configuration")
    verify_same_start(checkpoint(base,0),checkpoint(trial,0),reconstruct_ir=True)
    return configs


def profile(data,xs,key):
    """Interpolate diagnostics at a crossing, retaining the IR energy low parts."""
    def column(field):
        return zip(*(p[field] for p in data),strict=True)
    if key=="E_1":
        return [math.fsum((interpolate(xs,hi),interpolate(xs,lo))) for hi,lo in
                zip(column(key),column("ir_lo"),strict=True)]
    return [interpolate(xs,values) for values in column(key)]


def select_events(events,onset):
    if onset:
        check({"xH2_0.5","xH2_0.25","surface"}<=events.keys(),"Missing dissociation or surface bracket")
        return events
    return {name:e for name,e in events.items() if name.startswith("density_")}


def surface_offsets(a,b):
    """Compare continuous fields at the earlier sampled detection, without extrapolation."""
    clocks=[[stamp(r,"time") for r in points] for _,_,points in (a,b)]
    earlier=min((row[-1] for row in clocks),key=lambda t:difference(t,clocks[0][-1]))
    offsets=[[difference(t,earlier) for t in row] for row in clocks]
    check(all(len(x)==2 and x[0]<=0<=x[1] and x[0]<x[1] for x in offsets),
          "Surface brackets do not overlap")
    return offsets


def spatial(roots,events):
    @lru_cache(None)
    def fields(root,i):
        return read(checkpoint(root,i),precise=True)[2]
    grid=fields(roots[0],0)["r"]
    for name,a in events[0].items():
        b=events[1][name]
        methods=(("linear",slice(1,3)),("left",slice(0,3)),("right",slice(1,4)))
        if name=="surface":
            methods=(("earlier_detection",slice(None)),)
            times=surface_offsets(a,b)
        for method,section in methods:
            states=[]
            for j,(root,(key,target,rows)) in enumerate(zip(roots,(a,b),strict=True)):
                data=[fields(root,r["step"]) for r in rows[section]]
                check(all(p["r"]==grid for p in data),"Moving grid")
                xs=times[j] if name=="surface" else [r[key]-target for r in rows[section]]
                states.append((data,xs))
            for field in ("T","rho","u","w","x_chem_2","E_1","F_1","E_3","F_3"):
                x,y=(profile(*s,field) for s in states)
                gap=[v-u for u,v in zip(x,y,strict=True)]
                index=max(range(len(x)),key=lambda i:abs(gap[i]))
                peak=max(map(abs,x))
                yield dict(event=name,method=method,field=field,location=index+1,
                           outer_cm=grid[index if field.startswith("F_") or field in ("u","w") else index+1],
                           base=x[index],trial=y[index],difference=gap[index],peak=peak,
                           relative_sup=abs(gap[index])/peak if peak else None)


def angular(root,label,events):
    with localcontext() as ctx:
        ctx.prec=80
        cfg,grid,bath,rays=ray_grid(checkpoint(root,0))
        steps=sorted({row["step"] for _,_,points in events.values() for row in points})
        for i in steps:
            snap=checkpoint(root,i)
            raw,t,state=read(snap,precise=True)
            check(cfg==raw and grid==state["r"],"Wrong ray grid or configuration")
            yield dict(case=label,step=i,time_s=t[0],time_lo_s=t[1],
                       **balance(bath,rays,history(snap,len(rays)),state["E_1"],state["ir_lo"]))


def work(root,label,events):
    steps=list(records(root/"solver.csv"))
    lo=0
    ends={}
    for name,(key,_,rows) in events.items():
        # Continuous markers have one additional sample on either
        # side of the crossing. The discrete flag has only its bracket.
        hi=rows[2 if key else 1]["step"]
        ends.setdefault(hi,[]).append(name)
    for hi,names in sorted(ends.items()):
        name=" ".join(names)
        part=steps[lo:hi]
        check(part and int(part[0]["step"])==lo+1 and int(part[-1]["step"])==hi,"Bad work range")
        costs={k:sum(int(s[k]) for s in part) for k in
               ("newton","gmres","rejected_newton","rejected_error","h2_transfers","h2_reuses")}
        yield dict(case=label,event=name,first=lo+1,last=hi,duration_s=math.fsum(float(s["dt_s"]) for s in part),
                   **costs,gmres_per_newton=costs["gmres"]/costs["newton"])
        lo=hi


def analyze(base,trial,out,power,*,onset=False):
    roots=(base,trial)
    configs=validate(*roots)
    events,ledgers=zip(*(track(root,c,power) for root,c in zip(roots,configs,strict=True)))
    events=[select_events(e,onset) for e in events]
    check(events[0].keys()==events[1].keys(),"Different landmarks")
    bounds,phases,costs=[],[],[]
    for name,a in events[0].items():
        bound,rows=pair(a,events[1][name])
        bounds.append(dict(event=name,**bound))
        for delta,left,right in rows:
            phases.append(dict(event=name,**delta,base_T_K=left["T_K"],base_xH2=left["xH2"]))
    energy=[]
    for root,label,e,ledger in zip(roots,("constant","reconstructed"),events,ledgers,strict=True):
        costs.extend(work(root,label,e))
        last=costs[-1]["last"]
        energy.append(dict(case=label,solver=ledger["solver"],**summary(list(budgets([root]))[:last])))
    out.mkdir()
    for name,rows in (("brackets",bounds),("phases",phases),("cost",costs),("energy",energy),
                      ("spatial",spatial(roots,events))):
        save(out/(name+".csv"),rows)
    check(base.parent==trial.parent,"Store both runs in the same comparison directory")
    compare_support(base.parent,out,(base.name,trial.name))
    if onset:
        save(out/"balance.csv",(row for root,e in zip(roots,events,strict=True)
                                for row in angular(root,root.name,e)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[1]=="--capture":
        snapshot(Path(sys.argv[2]),Path(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))
    elif sys.argv[1]=="--onset":
        analyze(*map(Path,sys.argv[2:5]),int(sys.argv[5]),onset=True)
    else:
        analyze(*map(Path,sys.argv[1:4]),int(sys.argv[4]))
