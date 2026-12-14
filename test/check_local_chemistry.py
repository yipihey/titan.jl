"""Reconcile six-species local sensitivities with Run 60 Newton and snapshot rows."""
import csv
from itertools import groupby
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import check_stage, read, rows, save
from cloud_prefix import pinned_provenance

SPECIES = ("Hp","H2","Hep","Hepp","Dp","HD")


def check_trace(folder,part,dt,previous):
    rad,_,metrics,state = check_stage(folder,part,dt,1e-6)
    data = rows(folder/f"{part}-species.csv")
    assert len(data)==6*len(state["T"])
    for j,r in enumerate(data):
        k,s=divmod(j,6)
        assert r["species"]==SPECIES[s] and int(r["shell"])==k+1
        assert r["mask"] in ("true","false") and r["reason"]==metrics["reason"]
        v={key:float(x) for key,x in r.items() if key not in ("species","reason","mask")}
        assert all(map(math.isfinite,v.values()))
        assert all(v[key]==rad[6*k][key] for key in ("theta","dt","tr","cap","tol","mass","iteration"))
        assert v["x"]==state[f"x_chem_{s+1}"][k]
        assert v["newton"]==v["reported"] and v["scale"]>=0 and 0<=v["weight"]<=1
        scale=v["scale"] or 1
        assert v["merit"]==v["snapshot_merit"]==v["weight"]*abs(v["reported"])/scale
        assert abs(v["reported"])/scale*v["weight"]<=v["tr"]<=v["cap"]
    theta=rad[0]["theta"]
    def coordinate(field):
        return theta*state[field][0]+(1-theta)*previous[field][0]
    for i,r in enumerate(data[:6],1):
        yield dict(r,initial=coordinate(f"x_chem_{i}"),T=coordinate("T"),rho=coordinate("rho"),
                   masked=sum(a["mask"]=="true" for a in data[i-1::6]))


def check_local(group,stage):
    assert len(group)==16
    assert [(int(r["count"]),int(r["bits"]),int(r["species"])) for r in group]==[
        (len(ids),p,i) for ids in ([2,6],range(1,7)) for p in (128,256) for i in ids]
    for a in group:
        v={key:float(x) for key,x in a.items()}
        assert all(map(math.isfinite,v.values()))
        r=stage[int(a["species"])-1]
        for x,y in (("T","T"),("rho","rho"),("x0","initial"),("residual","reported"),
                    ("mass","mass"),("new","new_mass"),("h","dt")):
            assert v[x]==float(r[y])
        assert v["storage"]+v["adv"]+v["mix"]-float(r["chem_g_s"])==v["residual"]
        assert v["residual"]*v["h"]/v["mass"]==v["raw_gap"]
        assert 0<v["x"]<1 and v["x"]+v["low"]==v["x"]
        shift=math.fsum([v["x"],v["low"],-v["x0"]])
        assert abs(shift-v["delta"])<=math.ulp(v["delta"])+math.ulp(v["low"])
        # Even the lower precision solve must close more tightly than one
        # binary64 spacing at a unit abundance, in stage fraction units.
        assert abs(v["solved_gap"])<math.ulp(1.)
    for n,block in groupby(group,key=lambda a:int(a["count"])):
        data=list(block)
        for a,b in zip(data[:n],data[n:],strict=True):
            assert all(a[key]==b[key] for key in ("x","low","delta","rounded_gap","p","ne","e"))
        for q in ("p","ne","e"):
            assert len({r[q] for r in data})==len({r[q+"0"] for r in data})==1
        last=data[-1]
        changes={q+"_change":float(last[q])-float(last[q+"0"]) for q in ("p","ne","e")}
        yield dict(step=last["step"],theta=last["theta"],count=n,
                   max_delta=max(abs(float(a["delta"])) for a in data),
                   max_round=max(abs(float(a["rounded_gap"])) for a in data),
                   max_split=max(abs(float(a["split_gap"])) for a in data),**changes)


def audit(root,prefix,trace,local,out):
    log=rows(prefix/"solver.csv")
    stages=[]
    totals=[]
    table=rows(local)
    keys=[int(r["step"]) for r in table]
    assert sorted(set(keys))==list(dict.fromkeys(keys))
    pinned_provenance(root,prefix/"prefix.sha256",set(keys)|{k-1 for k in keys})
    for step,block in groupby(table,key=lambda r:int(r["step"])):
        folder=trace/str(step)
        prev=read(root/"ck"/f"ck_{step-1:09d}.h5")[2]
        subprocess.run(["h5diff","-q",root/"ck"/f"ck_{step:09d}.h5",folder/"bins-1.h5"],check=True)
        clock=log[step-1]
        assert int(clock["step"])==step and clock["mode"]=="trbdf2"
        for part,(theta,records) in zip(("tr","bdf"),groupby(block,key=lambda r:float(r["theta"])),strict=True):
            stage=list(check_trace(folder,part,float(clock["dt_s"]),prev))
            assert theta==float(stage[0]["theta"])
            stages.extend(dict(step=step,**r) for r in stage)
            totals.extend(check_local(list(records),stage))
    out.mkdir()
    save(out/"stages.csv",stages)
    save(out/"effects.csv",totals)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    audit(*map(Path,sys.argv[1:]))
