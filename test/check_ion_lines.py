"""Reconstruct source, transport and total work on each line iteration."""
from pathlib import Path
import csv
import math
import sys
import tomllib

from check_ion_dynamics import EPS, SPECIES, audit, digest, numeric, read, save, source, shell_volume
from check_ion_flow import snapshot, mixed_contract


def checkpoint(series,root):
    directory=root/"checkpoint"
    meta=tomllib.loads((directory/"latest.toml").read_text())
    path=directory/"transport.toml"
    assert digest(path)==meta["sha256"]
    contract=meta["contract"]
    assert contract["format"]=="moving-line-power-1" and contract["parts"]==32
    assert contract["boundary"]==digest(root/"boundary.toml")
    assert contract["forcing"]==[digest(series/f"checkpoint-{n}/stream.h5") for n in range(292,304)]
    assert contract["driver"]==digest(Path(__file__).with_name("ion_flow.jl"))
    for name,sha in contract["scripts"].items():
        assert sha==digest(Path(__file__).with_name(name+".jl"))
    return tomllib.loads(path.read_text())


def check(trial,lines,data,halo,config,N,count,saved):
    with (trial/"profile.csv").open() as ref, (lines/"profile.csv").open() as states, \
            (lines/"power.csv").open() as powers, (lines/"iterations.csv").open() as iterations:
        gas,flux,reports=map(csv.DictReader,(states,powers,iterations))
        ref=csv.DictReader(ref)
        initial=old=read(ref,292,0,N,0.)
        masses=[s["rho"]*shell_volume(initial[j-1]["r"] if j else 0.,s["r"])
                for j,s in enumerate(initial)]
        loss=[0.]*100
        elapsed=0.
        for j in range(count):
            n,i=293+j//N,j%N+1
            dt=data[n][1]/N
            elapsed+=dt
            reference=read(ref,n,i,N,dt)
            for it in range(1,config["solver"]["newton_max_iter"]+1):
                report=numeric(next(reports))
                key=(n,i,N,dt,it)
                names=("step","i","N","dt","pass")
                assert tuple(report[k] for k in names)==key
                new=read(gas,n,i,N,dt)
                assert all(s["pass"]==it for s in new)
                if j==0 and it==1:
                    assert all(all(s[k]==v for k,v in r.items()) for s,r in zip(new,reference))
                assert report["u"]==new[0]["u"] and report["central_T"]==new[0]["T"]
                assert report["error"]<=256*EPS
                balance=audit(old,new,initial,masses,halo,config["hydro"],dt,loss)
                luminosity=0.
                cost=[]
                delta=[]
                scale=[]
                mismatch=[]
                signs=[]
                held=[]
                for k,(m,s) in enumerate(zip(masses,new)):
                    p=numeric(next(flux))
                    assert tuple(p[a] for a in names)==key
                    assert (p["k"],p["m"],p["held"],p["inner"])==(k+1,m,loss[k],luminosity)
                    power=p["outer"]-p["inner"]
                    held.append(m*loss[k])
                    luminosity=p["outer"]
                    material=(p["emitted"]-p["absorbed"])/s["rho"]*m
                    mismatch.append(abs(power-material))
                    signs.append(power*material<0)
                    err=abs(power-m*loss[k])
                    cost.append(err*dt/m/(5/3*s["pressure"]/s["rho"]))
                    delta.append(err)
                    scale.append(abs(power))
                    loss[k]=power/m
                assert luminosity==report["L"]
                norm=math.fsum(scale)
                relative=math.fsum(delta)/norm
                thermal=max(cost)
                closure=math.fsum(mismatch)/norm
                for k,x in (("relative",relative),("thermal",thermal),("closure",closure)):
                    assert math.isclose(x,report[k],rel_tol=32*EPS),(k,x,report[k])
                tol=config["solver"]["h2_coupling_tol"]
                assert report["tol"]==tol and closure<=tol
                if max(relative,thermal)<=tol:
                    break
            else:
                raise AssertionError("Unresolved H2 feedback")
            if N==32 and j==3:
                assert saved["step"]==4 and saved["masses"]==masses
                assert saved["moving"]["loss"]==loss
                for key in ("u","r"):
                    assert saved["moving"][key]==[0.]+[s[key] for s in new]
                for s,cell in zip(new,saved["cells"],strict=True):
                    assert all(s[k]==cell[k] for k in ("T","rho","pressure","energy"))
                    assert [s[k] for k in SPECIES]==cell["z"]
                    assert all(abs(s[k]/t-1)<=64*EPS for k,t in zip(("H","D","He"),cell["totals"]))
            def peak(key):
                return max(abs(s[key]-b[key])/(1 if key=="u" else b[key]) for s,b in zip(new,reference))
            yield dict(N=N,step=n,i=i,elapsed=elapsed,dt=dt,passes=it,L=luminosity,
                        held_L=math.fsum(held),
                        relative=relative,thermal=thermal,closure=closure,opposed=sum(signs),
                        u=new[0]["u"],du=new[0]["u"]-reference[0]["u"],
                        max_du=peak("u"),dT=peak("T"),dp=peak("pressure"),
                        h2=max(abs(s["h2"]-b["h2"]) for s,b in zip(new,reference)),
                        **balance)
            old=new
        assert all(next(stream,None) is None for stream in (gas,flux,reports))


def main(series,root,trials,out):
    data=source(series)
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    _,contract=mixed_contract(200)
    config=snapshot(series/"checkpoint-292",contract).config
    saved=checkpoint(series,root)
    results=[]
    for N,count in ((32,8),(4,44)):
        results.extend(check(trials/str(N),trials/f"lines{N}",data,halo,config,N,count,saved))
    save(out/"lines.csv",results)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SERIES ROOT TRIALS OUT")
    main(*map(Path,sys.argv[1:]))
