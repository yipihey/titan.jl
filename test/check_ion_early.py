"""Check earlier initializations, disjoint forcing intervals and mass coordinates."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_ion_dynamics import BASE, EPS, audit, digest, geometry, read, save, shell_volume, track
from check_ion_flow import (clock, clock_after, initial_inventory, mixed_contract, numeric, rows,
                            snapshot)
from itertools import accumulate

MIXED=BASE/"transition/mixed"


def timeline(series,start):
    _,contract=mixed_contract(200)
    data={}
    for n in range(start,304):
        segment=series if n>=292 else MIXED/f"early{next(i for i in (254,260,264,280,292) if i>=n)}/leg"
        s=snapshot(segment/f"checkpoint-{n}",contract)
        row=next(a for a in rows(segment/"steps.csv") if int(a["step"])==n)
        dt=float(row["dt"])
        assert clock(row)==(s.time,s.time_lo)
        if n>start:
            assert clock_after(prev,dt)==clock(row)
            assert s.state["r"]==data[start][0]["r"] and s.config==cfg
        else:
            cfg=s.config
        prev=clock(row)
        data[n]=s.state,dt
    return data,cfg


def schedule(rejected,n,N,duration,validate=None):
    # Reconstruct the binary subdivision tree from the failed proposals.
    stack=[(i,N) for i in range(N,0,-1)]
    while stack:
        i,parts=stack.pop()
        dt=duration/parts
        failure=rejected.pop((n,i,parts),None)
        if failure is None:
            yield i,parts,dt
        else:
            assert float(failure["dt"])==dt
            if validate:
                validate(failure)
            else:
                mechanics=failure["reason"].startswith("momentum ")
                assert 1<=int(failure["row"])<=(100 if mechanics else 11)
                assert float(failure["error"])>(256 if mechanics else 64)*EPS
            stack.extend([(2*i,2*parts),(2*i-1,2*parts)])


def measure(folder,data,halo,hydro,start,N):
    frame=data[start][0]
    ref=data[292][0]
    target=ref["rho"][0]*shell_volume(0.,ref["r"][1])
    elapsed=-math.fsum(data[n][1] for n in range(start+1,293))
    failures=rows(folder/"reject.csv") if (folder/"reject.csv").exists() else []
    rejected={tuple(int(r[k]) for k in ("step","i","N")):r for r in failures}
    assert len(rejected)==len(failures)
    with (folder/"profile.csv").open() as handle:
        stream=csv.DictReader(handle)
        base=old=read(stream,start,0,N,0.)
        r,u=geometry(old)
        assert r==frame["r"] and u[1:]==frame["u"][1:] and abs(frame["u"][0])<sys.float_info.min
        masses=[]
        for j,s in enumerate(base):
            values=initial_inventory(frame,j)
            assert all(s[k]==values[k] for k in values.keys() & s.keys())
            assert s["nHm"]==s["nH2p"]==0.
            masses.append(s["rho"]*shell_volume(r[j],r[j+1]))
        m=list(accumulate(masses,initial=0.))
        records=iter(rows(folder/"steps.csv"))
        for n in range(start+1,304):
            snap,duration=data[n]
            for i,parts,dt in schedule(rejected,n,N,duration):
                report=numeric(next(records))
                assert (report["step"],report["i"],report["N"],report["dt"])==(n,i,parts,dt)
                new=read(stream,n,i,parts,dt)
                check=audit(old,new,base,masses,halo,hydro,dt)
                assert report["error"]<=256*EPS
                s=new[0]
                assert (report["u"],report["rad"],report["central_T"])==(s["u"],s["r"],s["T"])
                r,u=geometry(new)
                motion=dict(r=r,u=u,m=m,rho=[v["rho"] for v in new])
                matched=track(motion,target)
                rr,uu=track(snap,target) if i==parts else (None,None)
                elapsed+=dt
                yield dict(start=start,N=N,step=n,i=i,parts=parts,elapsed=elapsed,dt=dt,iter=int(report["iter"]),
                           builds=int(report["builds"]),core_mass=masses[0],core_u=s["u"],
                           core_r=s["r"],rho=s["rho"],T=s["T"],mp=s["mp"],h2=s["h2"],hm=s["hm"],
                           target=target,r=matched[0],u=matched[1],ref_r=rr,ref_u=uu,
                           ref_T=snap["T"][0] if i==parts else None,**check),new
                old=new
        assert next(stream,None) is None and next(records,None) is None and not rejected


def main(series,root,trials,out,names):
    boundary=root/"boundary.toml"
    assert digest(boundary)==tomllib.loads((BASE/"contract.toml").read_text())["run"]["boundary.toml"]
    halo=tomllib.loads(boundary.read_text())["ext_halo"]
    cases=[tuple(map(int,name.split("-"))) for name in names]
    data,cfg=timeline(series,min(n for n,_ in cases))
    history=[]
    summary=[]
    refinement=[]
    previous={}
    for name,(start,N) in zip(names,cases,strict=True):
        records=[]
        profiles={}
        for row,profile in measure(trials/name,data,halo,cfg["hydro"],start,N):
            records.append(row)
            if row["i"]==row["parts"]:
                profiles[row["step"]]=profile
        history.extend(records)
        final=records[-1]
        peak={k:max(abs(x[k]) for x in records) for k in ("momentum","energy","whole","whole_relative")}
        turns=[p for p,q in zip(records[1:],records) if q["u"]*p["u"]<0]
        summary.append(dict(start=start,N=N,steps=len(records),rejected=len(records)-(303-start)*N,
                            iterations=sum(x["iter"] for x in records),
                            initial_T=data[start][0]["T"][0],first_mp=records[0]["mp"],
                            first_T=records[0]["T"],turns=len(turns),min_u=min(x["u"] for x in records),
                            **{k:final[k] for k in ("core_mass","core_u","T","rho","h2","mp","target","r","u")},
                            **peak))
        if start in previous:
            coarse,prior=previous[start]
            assert coarse<N
            for key in ("r","u","T","pressure","h2","mp"):
                diff,n,k=max((abs(a[key]-b[key])/(b[key] if key in ("r","pressure","T") else 1),n,k)
                    for n in profiles for k,(a,b) in enumerate(zip(prior[n],profiles[n]),1))
                refinement.append(dict(start=start,coarse=coarse,fine=N,field=key,peak=diff,step=n,k=k))
        previous[start]=(N,profiles)
    out.mkdir()
    save(out/"summary.csv",summary)
    save(out/"history.csv",history)
    if refinement:
        save(out/"refinement.csv",refinement)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<6:
        raise SystemExit("Expected SERIES ROOT TRIALS NEW_OUT START-N ...")
    main(*map(Path,sys.argv[1:5]),sys.argv[5:])
