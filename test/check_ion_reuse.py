"""Check the adaptive implicit solution, counts and equal-time differences."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys
import tomllib

from check_ion_clock import digest,save,verify
from check_ion_mesh import lw_alone
from check_ion_radhydro import TOL,table
from report_ion_clock import integrated

MOTION="5cc876617af8fefcc7b2dd0f08221ff606d36efbb7c8611b072e9bf0b3e0ac2b"
NEARBY="553ed53074cc840f1fcfc1079ec31f07512d31388f3d55be452c2ea71786c60e"


def checkpoint(folder):
    return tomllib.loads((folder/"checkpoint/state.toml").read_text())


def contracts(control,run,motion):
    def info(path):
        return tomllib.loads((path/"step-1/checkpoint/latest.toml").read_text())
    a,b=info(control),info(run)
    assert a["runtime"]==b["runtime"]
    old,new=a["contract"],b["contract"]
    assert new.pop("reuse_tangent") is True
    # All other solver files, boundary, initial profile and time controller
    # must be identical. Updated drivers instrument the solve and include
    # the thermal reconstruction support (unused on this grid).
    for name in ("ion_clock","ion_thermal","ion_radhydro","ion_reuse"):
        assert new["driver"].pop(name)==digest(Path(__file__).with_name(name+".jl"))
        if name!="ion_reuse":
            old["driver"].pop(name)
    key="scripts/ion_motion.jl"
    assert old["solver"].pop(key)=="044a06ccd6dc5318bc052a72310687b2cb1c5adcb04a2dad41d7735316d7b228"
    assert new["solver"].pop(key)==motion
    assert old==new
    for key in ("bath","start"):
        assert digest(control/f"step-1/{key}.csv")==digest(run/f"step-1/{key}.csv")
    return old["limit"]


def counted(folder):
    """Each consecutive pair in one line pass implies one completed correction."""
    with (folder/"linear.csv").open() as f:
        obs=list(csv.DictReader(f))
    newton=table(folder,"newton")
    used=fallback=work=0
    for p,rows in groupby(newton,key=lambda r:r["pass"]):
        rows=list(rows)
        for j,(s,t) in enumerate(zip(rows,rows[1:])):
            r=obs[work]
            assert s["iter"]==j and t["iter"]==j+1
            assert all(float(r[key])==s[key] for key in ("n","i","N","dt","pass","iter"))
            assert r["reused"] in ("true","false") and r["retry"] in ("true","false")
            reuse,retry=r["reused"]=="true",r["retry"]=="true"
            assert not (reuse and retry)
            if reuse or retry:
                assert j>0
                for state in (rows[j-1],s):
                    assert state["force"]<=TOL and state["score"]>TOL and 12<=state["row"]<=17
            if reuse:
                assert t["merit"]<s["merit"] or t["score"]<=TOL
            work+=1
            used+=reuse
            fallback+=retry
    assert len(obs)==work
    return dict(corrections=work,builds=work-used,reused=used,retries=fallback)


def differences(control,trial):
    """No interpolation. Compare only samples with matching two-word clocks."""
    a,b=map(checkpoint,(control,trial))
    assert a["mass"]==b["mass"]
    assert all(a["clock"][key]==b["clock"][key] for key in ("time","time_lo"))
    gas=list(zip(a["gas"],b["gas"],strict=True))
    def scalar(key,relative=False):
        return max(abs(x[key]-y[key])/(abs(x[key]) if relative else 1.) for x,y in gas)
    def dist(key):
        return max(abs(x-y) for x,y in zip(a[key],b[key],strict=True))
    def species(i):
        return max(abs(x["z"][i]/x["rho"]-y["z"][i]/y["rho"])/x["totals"][0] for x,y in gas)
    # Use the group-wise maximum for flux. At the reflecting origin
    # the two fluxes are exactly zero. Cell-wise relative flux is undefined.
    def band(key):
        result=[]
        for g in range(6):
            left,right=a[key][g::6],b[key][g::6]
            scale=max(map(abs,left))
            change=max(abs(u-v) for u,v in zip(left,right,strict=True))
            if not scale:
                assert not change
            result.append(change/scale if scale else 0.)
        return max(result)
    line=math.fsum(abs(u-v) for u,v in zip(a["line_power"],b["line_power"],strict=True))
    denominator=math.fsum(map(abs,a["line_power"]))
    return dict(control=a["step"],trial=b["step"],time=a["clock"]["time"],
                time_lo=a["clock"]["time_lo"],temperature=scalar("T"),pressure=scalar("pressure",True),
                rho=scalar("rho",True),velocity=dist("u"),radius=dist("r"),h2=2*species(2),
                species=max(map(species,range(12))),energy=band("E"),flux=band("F"),
                line_power=dist("line_power"),line_relative=line/denominator,same_clock=a["clock"]==b["clock"],
                same_state=a==b)


def study(control,run,source,boundary,out,stop=None,*,nearby=False):
    limit=contracts(control,run,NEARBY if nearby else MOTION)
    history=[]
    comparisons=[]
    per_step=[]
    times={}
    for label,folder in (("control",control),("reuse",run)):
        steps,profiles,costs,rejected,target=verify(folder,source,boundary,limit,stop)
        last=steps[-1]
        if stop is None:
            assert (last["time"],last["time_lo"])==(target,0.)
        heat=list(integrated(folder,steps,profiles))
        work=sum(s["work"] for s in steps)
        failed=0
        for a in rejected:
            path=folder/f"rejected-{a['step']}-{a['attempt']}"
            if label=="reuse":
                failed+=counted(path)["builds"]
            else:
                failed+=sum(r["iter"]>0 for r in table(path,"newton"))
        for s in steps:
            path=folder/f"step-{s['step']}"
            key=s["time"],s["time_lo"]
            if label=="control":
                times[key]=path
                continue
            counts=counted(path)
            assert counts["corrections"]==s["work"]
            per_step.append(dict(step=s["step"],time=s["time"],time_lo=s["time_lo"],dt=s["dt"],
                                 criterion=s["criterion"],zone=s["zone"],passes=s["passes"],**counts))
            if key in times:
                comparisons.append(differences(times[key],path))
        history.append(dict(case=label,count=len(steps),seconds=last["time"],low=last["time_lo"],
            corrections=work,builds=sum(r["builds"] for r in per_step) if label=="reuse" else work,
            retries=sum(r["retries"] for r in per_step),rejected=len(rejected),failed_builds=failed,
            lw_largest=sum(c["largest"] for c in costs),lw_alone=lw_alone(folder,steps,costs),
            temperature=last["T"],speed=last["mass_velocity"],passes=sum(s["passes"] for s in steps),
            lw_loss=max(r["forward"] for r in heat),
            **{k:max(abs(s[k]) for s in steps) for k in ("energy","group","momentum","moment",
                                                          "closure","whole","whole_relative")}))
    assert comparisons
    if stop is None:
        assert comparisons[-1]["time"]==target and comparisons[-1]["time_lo"]==0.
    out.mkdir()
    for name,records in (("summary",history),("steps",per_step),("common",comparisons)):
        save(out/(name+".csv"),records)
    print("Matched clocks",len(comparisons),"identical states",sum(r["same_state"] for r in comparisons))
    for s in history:
        print(s["case"],s["count"],s["seconds"],s["corrections"],s["builds"],s["retries"])


if __name__=="__main__":
    import argparse
    if not __debug__:
        raise SystemExit("Checks require assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("control","run","source","boundary","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("stop",type=int,nargs="?")
    parser.add_argument("--nearby",action="store_true",help="Expect the radiation displacement check")
    study(**vars(parser.parse_args()))
