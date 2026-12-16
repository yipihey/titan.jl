"""Reconstruct all six storage and exchange equations in closed shells."""
import math
from collections import Counter
from pathlib import Path
import sys

from check_ion_dynamics import EPS, KB, SPECIES, material, numeric, rows, save
from check_ion_early import initial_inventory, timeline
from lw_budget import band

STEPS=(254,260,270,278,292)


def audit(directory,data,steps,levels,zones,coefficient,budget):
    failures=rows(directory/"failures.csv") if (directory/"failures.csv").exists() else []
    failed={tuple(int(r[k]) for k in ("step","k","N","i")):r for r in failures}
    assert len(failures)==len(failed)
    gas=iter(rows(directory/"gas.csv"))
    groups=iter(rows(directory/"groups.csv"))
    for n in steps:
        snap=data[n][0]
        duration=data[n+1][1]
        for k in zones:
            init=initial_inventory(snap,k-1)
            for N in levels:
                field=[snap[f"E_{g}"][k-1] for g in range(1,7)]
                T=init["T"]
                for i in range(1,N+1):
                    key=n,k,N,i
                    if key in failed:
                        fail=failed.pop(key)
                        assert float(fail["error"])>64*EPS and 1<=int(fail["row"])<=17
                        break
                    r=numeric(next(gas))
                    assert tuple(r[j] for j in ("step","k","N","i"))==key
                    assert r["dt"]==duration/N and r["rho"]==init["rho"] and r["T0"]==init["T"]
                    assert min(r["T"],r["pressure"],*(r[s] for s in SPECIES))>0
                    assert r["defect"]<=64*EPS
                    values=material(r)
                    if i==1:
                        energy=r["e0"]
                    scale=init["nH_tot"]*KB*T
                    initial=(init["nH_tot"],init["d_over_h"]*init["nH_tot"],
                             init["nHe"]+init["nHep"]+init["nHepp"])
                    for species,total in zip(("H","D","He"),initial,strict=True):
                        assert abs(values[species]*r["rho"]/total-1)<=64*EPS
                    first=energy
                    energy=r["energy"]
                    T=r["T"]
                    gas_delta=(energy-first)*r["rho"]
                    delta=[]
                    balance=[]
                    gross=[]
                    net=[]
                    for g in range(6):
                        b=numeric(next(groups))
                        assert tuple(b[j] for j in ("step","k","N","i"))==key
                        assert b["g"]==g+1 and b["dt"]==r["dt"] and b["old"]==field[g] and b["new"]>0
                        field[g]=b["new"]
                        delta.append(b["new"]-b["old"])
                        terms=(b["absorption"],-b["emission"],-b["lines"])
                        net.extend(terms)
                        power=math.fsum(map(abs,terms))
                        gross.append(power)
                        rel=abs(math.fsum((b["new"],-b["old"],*terms)))/(b["new"]+b["old"]+power)
                        if g==2:
                            dose=coefficient*r["dt"]
                            exposure=dose*max(b["old"],b["new"])
                            lw_error=abs(math.fsum((b["new"],-b["old"],*terms)))
                            weak=10<=r["T0"]<=1e4 and 10<=T<=1e4 and exposure<=budget/N
                            if rel>68*EPS:
                                assert weak and dose*lw_error<=budget/N and lw_error<=68*EPS*scale
                        else:
                            assert rel<=68*EPS,(key,g,rel)
                        balance.append(rel)
                    total=abs(math.fsum([gas_delta,*delta]))/scale
                    assert total<=68*EPS,(key,total)
                    yield dict(step=n,k=k,N=N,i=i,dt=r["dt"],T0=r["T0"],T=T,
                               pressure=r["pressure"],h2=values["h2"],mp=values["mp"],e=values["e"],
                               energy=energy,gas_change=gas_delta,thermal=scale,
                               stored=math.fsum(delta),closure=total,group=max(balance),
                               direct=abs(math.fsum([gas_delta,*(-x for x in net)]))/scale,
                               lw_storage=delta[2],lw_gross=gross[2],lw_balance=balance[2],lw_E=field[2],
                               lw_thermal=lw_error/scale,lw_exposure=exposure,lw_dose_error=dose*lw_error,
                               work=int(r["iter"]),retry=int(r.get("retry",0)))
    assert next(groups,None) is None and next(gas,None) is None and not failed


def verify(series,path,out):
    data,cfg=timeline(series,min(STEPS))
    g,coefficient=band(cfg["radiation"]["edges_ev"])
    assert g==3
    out.mkdir()
    reference={}
    tighter={}
    comparison=[]
    for name,budget in (("scan",0.),("logged",0.),("tight",1e-7),("budget",1e-6)):
        states=list(audit(path/name,data,STEPS,[1],range(1,101),coefficient,budget))
        save(out/f"{name}.csv",states)
        failures=Counter(int(r["row"]) for r in rows(path/name/"failures.csv"))
        assert sum(failures.values())+len(states)==500
        cases={(r["step"],r["k"]):r for r in states}
        if name=="tight":
            tighter=cases
        if name=="budget":
            assert tighter.keys()<=cases.keys()
            rows_to_compare=[]
            for key,before in tighter.items():
                after=cases[key]
                rows_to_compare.append(dict(step=key[0],k=key[1],**{
                    field:after[field]-before[field] for field in ("T","h2","pressure","lw_E","e","mp")}))
            save(out/"sensitivity.csv",rows_to_compare)
        if name=="logged":
            assert all(cases[key]==r for key,r in reference.items())
        if budget==0:
            reference=cases
        shared=cases.keys() & reference.keys()
        impact={}
        for field in ("T","pressure","h2","e","lw_E"):
            impact[field]=max(abs(cases[k][field]-reference[k][field])/
                              (reference[k][field] if field in ("T","pressure") else 1) for k in shared)
        changed=[r for r in states if r["lw_balance"]>68*EPS]
        comparison.append(dict(name=name,budget=budget,success=len(states),failed_lw=failures[14],
              weak=len(changed),lost=len(reference)-len(shared),shared=len(shared),**impact,
              max_thermal=max((r["lw_thermal"] for r in changed),default=0.),
              max_dose=max((r["lw_dose_error"] for r in changed),default=0.),
              closure=max(r["closure"] for r in states),direct=max(r["direct"] for r in states)))
    save(out/"comparison.csv",comparison)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SERIES TRIALS NEW_OUT")
    verify(*map(Path,sys.argv[1:]))
