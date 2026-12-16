"""Reconstruct donor fluxes and check every finite-inventory shell balance."""
from pathlib import Path
import math
import sys
import tomllib

from check_hot_chemistry import initial_inventory
from check_ion_motion import clock, clock_after, mixed_contract, snapshot, shell_volume
from check_ion_trbdf2 import EPS, SPECIES, indexed, numeric, rows, save
from check_scatter_window import digest
from cloud_dissociation import KB

LEVELS=(1,2,4,8,16)
STEPS=range(293,304)


def source(series):
    _,contract=mixed_contract(200)
    times={int(x["step"]):x for x in rows(series/"steps.csv")}
    data={}
    for n in range(292,304):
        s=snapshot(series/f"checkpoint-{n}",contract)
        dt=float(times[n]["dt"])
        assert clock(times[n])==(s.time,s.time_lo)
        if n>292:
            assert clock_after(clock(times[n-1]),dt)==clock(times[n])
            assert s.state["r"]==data[292][0]["r"]
        data[n]=s.state,dt
    return data


def material(r):
    h=math.fsum([r["nH"],r["nHp"],2*r["nH2"],r["nHm"],2*r["nH2p"],r["nHD"]])
    d=math.fsum([r["nD"],r["nDp"],r["nHD"]])
    he=math.fsum([r["nHe"],r["nHep"],r["nHepp"]])
    q=math.fsum([r["ne"],r["nHm"],-r["nH2p"],-r["nHp"],-r["nHep"],-2*r["nHepp"],-r["nDp"]])
    assert abs(q)<=128*EPS*(r["ne"]+r["nHm"])
    return dict(H=h/r["rho"],D=d/r["rho"],He=he/r["rho"],
                h2=2*r["nH2"]/h,ions=(r["nHm"]+2*r["nH2p"])/h,
                mp=2*r["nH2p"]/h,hm=r["nHm"]/h,e=r["ne"]/h)


def read_cells(records,n,i,N):
    result=[]
    for k in range(1,101):
        r=numeric(next(records))
        assert (r["step"],r["i"],r["N"],r["k"])==(n,i,N,k)
        assert min(r[j] for j in ("rho","pressure","T","mass"))>0
        if i:
            assert min(r[j] for j in SPECIES)>0
        r.update(material(r))
        result.append(r)
    return result


def balance(old,new,outer,f):
    # Reconstruct signed advected volumes and energy directly at faces.
    # Internal face contributions cancel pairwise in the global ledger.
    donor=[new[0]]+[new[j-1] if f[j]>=0 else new[j] for j in range(1,len(new))]
    donor.append(outer if f[-1]<0 else new[-1])
    volume=[dm/r["rho"] for dm,r in zip(f,donor,strict=True)]
    energy=[]
    work=[]
    worst={key:0. for key in ("mass","H","D","He","energy")}
    for j,(a,b) in enumerate(zip(old,new,strict=True)):
        pdv=.5*(a["pressure"]+b["pressure"])*(volume[j+1]-volume[j])
        work.append(pdv)
        for key in worst:
            def flux(row,m):
                return m if key=="mass" else m*row[key]
            delta=math.fsum([flux(b,b["mass"]),-flux(a,a["mass"]),
                             flux(donor[j+1],f[j+1]),-flux(donor[j],f[j]),
                             pdv if key=="energy" else 0.])
            scale=flux(a,a["mass"])
            if key=="energy":
                scale=a["mass"]*a["H"]*KB*a["T"]
                energy.extend([b["mass"]*b[key],-a["mass"]*a[key]])
            worst[key]=max(worst[key],abs(delta)/scale)
    boundary=f[-1]*donor[-1]["energy"]
    residual=math.fsum([*energy,*work,boundary])
    heat=math.fsum(a["mass"]*a["H"]*KB*a["T"] for a in old)
    return dict(**worst,global_error=abs(residual)/heat,work=math.fsum(work),boundary=boundary)


def run(trial,data,N,*,fixed=False):
    records=iter(rows(trial/"states.csv"))
    reports=iter(rows(trial/"work.csv"))
    old=read_cells(records,292,0,N)
    outer=old[-1]
    if fixed:
        gas=indexed(trial/"reference.csv","step","k")
        previous=[r["energy"] for r in old]
    s,_=data[292]
    volume=[shell_volume(a,b) for a,b in zip(s["r"],s["r"][1:])]
    for j,r in enumerate(old):
        first=initial_inventory(s,j)
        assert all(first[k]==r[k] for k in first.keys() & r.keys())
        assert r["mass"]==s["m"][j+1]-s["m"][j] and r["out"]==r["ions"]==0
    history=[]
    profiles={}
    for n in STEPS:
        prev,_=data[n-1]
        ref,dt=data[n]
        if fixed:
            target=[float(gas[str(n),str(k)]["energy"]) for k in range(1,101)]
        f=[0.]+[(a-b)/N for a,b in zip(prev["m"][1:],ref["m"][1:],strict=True)]
        for i in range(1,N+1):
            r=numeric(next(reports))
            assert (r["step"],r["i"],r["N"],r["dt"])==(n,i,N,dt/N)
            assert 0<=r["error"]<=64*EPS and 0<=r["defect"]<=64*EPS
            assert 100<=r["solves"]<=100*r["pass"]
            new=read_cells(records,n,i,N)
            assert r["central_T"]==new[0]["T"] and f[1:]==[a["out"] for a in new]
            ledger=balance(old,new,outer,f)
            geom=max(abs(x["mass"]/(x["rho"]*v)-1) for x,v in zip(new,volume,strict=True))
            mismatch=max(abs(x["rho"]/ref["rho"][j]-1) for j,x in enumerate(new)) if i==N else 0.
            # Four density/mass operations per substep, plus the two
            # differences of stored mass coordinates and the shell geometry.
            assert max(geom,mismatch)<=(64+4*N*len(STEPS))*EPS
            # Independent checks include both stored endpoints. Reserve
            # 32 more eps for the face products and volume conversions.
            assert max(ledger[key] for key in ("mass","H","D","He"))<=160*EPS
            if fixed:
                # Energy is imposed throughout this separate control.
                # Its difference from the energy flux ledger measures
                # the required forcing, not a conservation defect.
                imposed=max(abs(b["energy"]-((1-i/N)*start+(i/N)*end))/(a["H"]*KB*a["T"])
                            for a,b,start,end in zip(old,new,previous,target,strict=True))
                assert imposed<=65*EPS
                ledger.update(imposed=imposed)
            else:
                assert max(ledger["energy"],ledger["global_error"])<=160*EPS
            history.append(dict(**r,**ledger,volume=geom,endpoint=mismatch))
            old=new
        profiles[n]=new
        if fixed:
            previous=target
    assert next(records,None) is None and next(reports,None) is None
    return history,profiles


def force(n,N,cells,face):
    # Change only gas pressure in the archived momentum balance.
    # This tests the reaction of the central gradient to the replay.
    a,b=cells[:2]
    scale=4*math.pi*face["radius_cm"]**2/face["dual_g"]
    delta=(a["pressure"]-b["pressure"])-(face["p"]-face["p_right"])
    return dict(step=n,N=N,original=face["du_dt"],gravity=face["gravity"],
                central_ratio=a["pressure"]/face["p"],delta=scale*delta,
                substituted=face["du_dt"]+scale*delta)


def checkpoint(series,cells):
    folder=Path(__file__).resolve().parents[1]/"docs/verification/primordial-cell/stages/flow/checkpoint-295"
    meta=tomllib.loads((folder/"latest.toml").read_text())
    contract=meta["contract"]
    assert contract["format"]=="neutral-HD-pressure-work-1" and contract["parts"]==4
    assert contract["driver"]==digest(Path(__file__).with_name("ion_flow.jl"))
    assert contract["forcing"]==[digest(series/f"checkpoint-{n}/stream.h5") for n in range(292,304)]
    assert contract["solver"]["Manifest.toml"]==digest(folder.parents[3]/"abn02-manifest.toml")
    file=folder/"transport.toml"
    assert digest(file)==meta["sha256"]
    data=tomllib.loads(file.read_text())
    assert data["step"]==295
    for m,r,s in zip(data["masses"],data["cells"],cells,strict=True):
        assert m==s["mass"] and all(r[k]==s[k] for k in ("rho","T","pressure","energy"))
        assert r["z"]==[s[k] for k in SPECIES]
        for v,k in zip(r["totals"][:3],("H","D","He"),strict=True):
            assert abs(v-s[k])<=64*EPS*v


def study(series,trials,out,levels=LEVELS):
    data=source(series)
    folder=series.parent/"profiles/x1"
    faces=indexed(folder/"faces.csv","step","face")
    meta=indexed(folder/"sources.csv","step")
    for n in STEPS:
        assert digest(series/f"checkpoint-{n}/stream.h5")==meta[str(n),]["checkpoint"]
    summary=[]
    comparison=[]
    endpoints=[]
    forces=[]
    prior=None
    for label in ("control",*levels):
        N=1 if label=="control" else label
        h,p=run(trials/str(label),data,N)
        if N==4:
            checkpoint(series,p[295])
        if label==1:
            assert p==prior
            assert (trials/"control/states.csv").read_bytes()==(trials/"1/states.csv").read_bytes()
        peak={k:max(r[k] for r in h) for k in ("mass","H","He","D","energy","global_error",
                                                "volume","endpoint","error","defect")}
        counts={key:sum(int(r[key]) for r in h) for key in ("solves","iterations","retries","neighbours")}
        summary.append(dict(label=label,steps=len(h),**counts,**peak))
        if N>1:
            for key in ("T","pressure","h2","mp","hm","e"):
                # Ion and molecular populations use absolute fractions of H.
                changes=[]
                for n in STEPS:
                    for j,(a,b) in enumerate(zip(prior[n],p[n],strict=True),1):
                        scale=b[key] if key in ("T","pressure") else 1.
                        changes.append((abs(a[key]-b[key])/scale,n,j))
                error,n,j=max(changes)
                comparison.append(dict(N=N,field=key,peak=error,step=n,k=j))
        if label!="control":
            for n in STEPS:
                forces.append(force(n,N,p[n],numeric(faces[str(n),"1"])))
                for k in (1,2,12,13,14,15,16,100):
                    a=p[n][k-1]
                    endpoints.append(dict(step=n,N=N,k=k,**{key:a[key] for key in
                        ("rho","T","pressure","h2","e","mp","hm","out")}))
        prior=p
    out.mkdir()
    for name,records in (("summary",summary),("refinement",comparison),
                         ("samples",endpoints),("forces",forces)):
        save(out/f"{name}.csv",records)
    checks=rows(trials/"charges.csv")
    assert [(int(r["N"]),int(r["step"])) for r in checks]==[(N,n) for N in levels for n in STEPS]
    for r in checks:
        assert all(0<=float(r[k])<=128*EPS for k in ("minus","plus","h2","hp","electron"))
    save(out/"charges.csv",checks)
    fixed=[]
    for N in (1,4,16):
        trial=trials/f"fixed{N}"
        gas=indexed(trial/"reference.csv","step","k")
        h,p=run(trial,data,N,fixed=True)
        for n in STEPS:
            face=numeric(faces[str(n),"1"])
            for k,key in ((1,"p"),(2,"p_right")):
                assert float(gas[str(n),str(k)]["pressure"])==face[key]
            s=p[n]
            fixed.append(dict(**force(n,N,s,face),
                residual=max(r["imposed"] for r in h if r["step"]==n),
                central_T=s[0]["T"],central_mp=s[0]["mp"],front_T=s[13]["T"],
                front_h2=s[13]["h2"],original_T=data[n][0]["T"][13],
                original_h2=data[n][0]["x_chem_2"][13]))
    save(out/"fixed.csv",fixed)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SERIES TRIALS NEW_OUTPUT")
    study(*map(Path,sys.argv[1:]))
