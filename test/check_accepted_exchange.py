"""Resolve accepted radiation defects by stage, material coupling and band."""
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from check_hot_background import C
from check_precision_defect import report
from check_radiation_trace import B, C2, GAMMA, NG, budget
from cloud_retry_cost import flag
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save


def stage(block, theta, duration, state):
    data = []
    dt = duration*(GAMMA if theta==0.5 else C2)
    for i, raw in enumerate(block):
        k,g = divmod(i,NG)
        r = {key:flag(raw,key) if key in ("combined","masked") else float(x)
             for key,x in raw.items()}
        assert all(map(isfinite,r.values()))
        assert (r["k"],r["g"],r["theta"],r["dt"])==(k+1,g+1,theta,dt)
        assert r["volume"]==shell_volume(*state["r"][k:k+2])
        if theta==1.:
            assert r["energy"]==state["E"][i]
        assert r["dm"]>0 and r["cs"]>0 and r["energy"]>0 and r["kap"]>=0
        assert 0<=r["delta"]<=max(0,r["room"])<=r["tol"]==1e-6
        if not g:
            cell=r
        for key in ("cs","dm","combined","temp","post_temp"):
            assert r[key]==cell[key]
        if data:
            assert (r["room"],r["delta"])==(data[0]["room"],data[0]["delta"])
        storage=r["volume"]/dt
        slope=storage+theta*r["dm"]*(C*r["kap"])
        r["stiffness"]=slope/storage
        r["frozen"]=-r["power"]/slope
        if r["masked"] or not r["combined"]:
            # The gas check already passed for every separate equation.
            assert r["shift"]==0
        data.append(r)
    assert len(data)==len(state["E"])==NG*len(state["T"])
    return data,dt*(1+B if theta==0.5 else 1.),None,state


def signed_gas(block,post=False):
    """Gas equation after undoing any sum with radiation, in tolerance units."""
    cell=block[0]
    p=cell["post_temp" if post else "temp"]
    if cell["combined"]:
        p-=sum(x["post" if post else "power"] for x in block)
    return p*cell["dt"]/(cell["tol"]*cell["dm"]*cell["cs"]**2)


def gas(block,post=False):
    return abs(signed_gas(block,post))


def accepted_stages(folder,p):
    """Reconstruct each stage pair and verify its integrated radiation ledger."""
    blocks=groupby(records(folder/"exchange.csv"),lambda x:int(x["step"]))
    steps=list(records(folder/"radiation.csv"))
    assert len(steps)==p
    for s,(step,raw) in zip(steps,blocks,strict=True):
        assert step==int(s["step"])
        duration=float(s["dt_s"])
        _,_,state=read(folder/f"trial-{step}.h5",precise=True)
        groups=groupby(raw,lambda x:float(x["theta"]))
        stages=[stage(block,theta,duration,state) for theta,block in groups]
        assert [x[0][0]["theta"] for x in stages]==[0.5,1.]
        before=budget(stages,"power")
        assert all(float(s[k])==v for k,v in before.items())
        yield step,stages,before


def audit(folder,p,totals,peaks):
    for step,stages,before in accepted_stages(folder,p):
        after=budget(stages,"post")
        k=before["shell"]
        g=before["group"]
        for data,h,_,_ in stages:
            cells=[data[i:i+NG] for i in range(0,len(data),NG)]
            worst=max(map(gas,cells))
            assert worst<=1
            r=cells[k-1][g-1]
            peaks.append(dict(parts=p,step=step,theta=r["theta"],k=k,g=g,combined=r["combined"],
                masked=r["masked"],relative=before["relative"],energy_erg=before["energy_erg"],
                post_relative=after["relative"],post_k=after["shell"],post_g=after["group"],
                stiffness=r["stiffness"],frozen_fraction=r["frozen"]/r["energy"],
                shift_fraction=r["shift"]/r["energy"],power_erg_s=r["power"],
                stage_erg=h*r["power"],post_stage_erg=h*r["post"],room=r["room"]))
            totals.append(dict(parts=p,step=step,theta=r["theta"],gas=worst,
                post_gas=max(gas(block,True) for block in cells),
                gross=fsum(h*abs(x["power"]) for x in data),
                combined=fsum(h*abs(x["power"]) for x in data if x["combined"]),
                post=fsum(h*abs(x["post"]) for x in data),
                changed=sum(x["shift"]!=0 for x in data),
                **{f"g{i+1}":fsum(h*abs(x["power"]) for x in data[i::NG]) for i in range(NG)}))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this verification")
    root,data,out=map(Path,sys.argv[1:4])
    parts=tuple(map(int,sys.argv[4:]))
    assert parts and parts==tuple(2**i for i in range(len(parts)))
    totals,peaks=[],[]
    for p in parts:
        audit(data/str(p),p,totals,peaks)
    report(root,data,out,1143,parts,span=3,observed=False)
    save(out/"bands.csv",totals)
    save(out/"response.csv",peaks)
