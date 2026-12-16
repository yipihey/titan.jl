"""Check the native molecular audit against the parent checkpoints.

The equilibrium calculation keeps T, the neutral hydrogen inventory and
the native excess chemical potentials fixed. The response of the coupled
system also includes changes in ionization, other reactions and energy.
"""
from itertools import groupby
import math
from pathlib import Path
import sys

from check_ir_mixed_trial import mixed_contract
from check_scatter_window import clock, digest, rows, save, snapshot
from cloud_chemistry import CHANNELS, M_H, M_HE
from cloud_dissociation import (H_LEVELS, dissociation_constant, neutral_mode,
                                partition, read_eos, read_states)


def initial_inventory(state,i):
    rho=state["rho"][i]
    p,d,he3,he4=(state[f"Y_nuc_{j}"][i] for j in range(1,5))
    hp,h2,hep,hepp,dp,hd=(state[f"x_chem_{j}"][i] for j in range(1,7))
    assert p>0 and min(d,he3,he4,hp,h2,hep,hepp,dp,hd)>=0
    X=p+2*d
    Y=3*he3+4*he4
    raw=d/math.sqrt(p*p+1e-120)
    ratio=raw/math.sqrt(math.sqrt(1+(raw*raw)**2))
    n=rho*X/M_H
    he=rho*Y/M_HE
    D=ratio*n
    values=dict(nH=n*(1-hp-h2-ratio*hd),nHp=n*hp,nH2=n*h2/2,nHe=he*(1-hep-hepp),
                nHep=he*hep,nHepp=he*hepp,nHD=D*hd,nDp=D*dp)
    return dict(rho=rho,T=state["T"][i],X=X,Y=Y,d_over_h=ratio,nH_tot=n,
                ne=n*hp+he*hep+2*(he*hepp)+D*dp,**values)


def verify_inventory(state,i,r):
    values=initial_inventory(state,i)
    assert all(x>=0 and x==r[k] for k,x in values.items())
    n=values["nH_tot"]
    assert min(r["nHm"],r["nH2p"])>=0
    # The six rates are in molecules/volume/time and dxdt counts nuclei.
    rates=[r[k] for k in CHANNELS]
    gap=math.fsum([*rates,-0.5*n*r["dxdt"]])
    assert abs(gap)<=8*math.ulp(math.fsum(map(abs,rates)))
    return dict(hm=r["nHm"]/n,ion=2*r["nH2p"]/n,
                trace=(r["nHm"]+2*r["nH2p"])/n,
                charge=(r["nH2p"]-r["nHm"])/r["ne"])


def neutral(r,levels,reference):
    t,h,m,he,n=(r[k] for k in ("T","nH","nH2","nHe","nH_tot"))
    zh=partition(t,H_LEVELS)
    zm=partition(t,levels)
    zref=partition(t,reference)
    # Recompute ideal translational and internal terms independently.
    # The excess chemical potentials come from the actual EOS evaluation.
    u=r["muH2"]-2*r["muH"]
    logk=math.log(dissociation_constant(t,zm))+2*math.log(zh/4)+u
    assert abs(logk-r["lnK"])<=64*math.ulp(max(abs(logk),abs(u),abs(r["lnK"]),1.))
    K=math.exp(logk)
    slope,eq=neutral_mode(t,h,m,he,K)
    _,alt=neutral_mode(t,h,m,he,K*zm/zref)
    _,ground=neutral_mode(t,h,m,he,dissociation_constant(t,zm))
    return dict(T=t,rho=r["rho"],H2=2*m/n,neutral_eq=2*eq/n,table_eq=2*alt/n,
                ideal_ground=2*ground/n,Z_ratio=zm/zref,lnK=logk,
                neutral_log_ratio=math.log(h*h/m)-logk,
                neutral_s=-1/slope if slope<0 else None,
                ion_log_ratio=math.log(r["nHp"]*r["ne"]/h)-r["lnK_H"],
                hm_log_ratio=math.log(h*r["ne"]/r["nHm"])-r["lnK_Hm"],
                h2p_log_ratio=math.log(h*r["nHp"]/r["nH2p"])-r["lnK_H2p"])

def inventories(series,parent,origin,lo,hi):
    seed,contract=mixed_contract(origin)
    steps={int(r["step"]):r for r in rows(series/"steps.csv")}
    groups=groupby(rows(parent/"species.csv"),key=lambda r:int(r["step"]))
    for step,source,(n,block) in zip(range(lo,hi+1),rows(parent/"sources.csv"),groups,strict=True):
        assert step==n==int(source["step"])
        folder=series/f"checkpoint-{n}"
        assert digest(folder/"stream.h5")==source["checkpoint"]
        packet=snapshot(folder,contract)
        assert packet.config==seed.config and clock(steps[n])==(packet.time,packet.time_lo)
        dt=float(source["dt"])
        assert dt==float(steps[n]["dt"]) and dt>0
        ngas=len(packet.state["T"])
        composition=[]
        for k,row in zip(range(1,ngas+1),block,strict=True):
            assert int(row["k"])==k
            r={key:float(x) for key,x in row.items()}
            assert all(math.isfinite(x) for x in r.values())
            fractions=verify_inventory(packet.state,k-1,r)
            composition.append(fractions)
            if k==1:
                central_row=r
        yield n,dt,central_row,composition


def audit(series,parent,origin,lo,hi,levels,reference):
    for n,dt,central_row,composition in inventories(series,parent,origin,lo,hi):
        centre=neutral(central_row,levels,reference)
        ngas=len(composition)
        result=dict(step=n,dt=dt,**centre,**composition[0])
        for key in ("trace","charge"):
            i=max(range(ngas),key=lambda i:abs(composition[i][key]))
            result[key+"_peak"]=composition[i][key]
            result[key+"_shell"]=i+1
        yield result


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=9:
        raise SystemExit("Expected SERIES NATIVE ORIGIN FIRST LAST DUNHAM TABLE_ROOT NEW_CSV")
    a,b,origin,lo,hi,levels,tables,out=sys.argv[1:]
    data=audit(Path(a),Path(b),int(origin),int(lo),int(hi),read_eos(Path(levels)),read_states(Path(tables)))
    save(Path(out),list(data))
