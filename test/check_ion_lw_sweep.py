"""Compare isolated LW predictions against the same old state and duration."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_ion_clock import read_clock
from check_ion_origin import conditional, digest, original, save, table
from check_ion_paired import Replay
from check_ion_radhydro import case, material

FILES=("faces","forces","gas","groups","iterations","lw","newton","power")


def one(base,run,pairs,n):
    direct=pairs/f"direct-{n}"
    trial=pairs/f"sweep-{n}"
    original_step=run/f"step-{n}"
    for name in FILES:
        file=name+".csv"
        assert (direct/file).read_bytes()==(original_step/file).read_bytes(),(n,file)
    folders=tuple(run/f"step-{j}" for j in range(1,n))+(trial,)
    return compare(direct,trial,n,replay(base,run,folders)[-1])


def replay(base,run,folders):
    initial,cfg,halo,rate,_=original(base/"initial")
    start=table(run/"step-1","start")
    n=len(folders)
    data={0:(initial,0.)}
    for j in range(1,n+1):
        data[j]=None,read_clock(run/f"step-{j}")["dt"]
    # Feed the identical prior line power, gas, velocity and six group
    # histories to the independent verifier through the branch point.
    steps,_,_=case(folders,0,1,data,cfg,halo,rate,cfg["solver"]["h2_coupling_tol"],
                   schedule=[(i,1,1) for i in range(n)],precise=True,replay_work=Replay(rate),
                   inventory=conditional(start))
    return steps


def compare(direct,trial,n,last):
    before=table(direct,"iterations")
    switches=table(trial,"sweep")
    newton=table(trial,"newton")
    assert len(switches)==last["passes"]
    for j,x in enumerate(switches,1):
        assert x["pass"]==j and max(x["other"],x["force"])<=x["after"]
        row,=[z for z in newton if z["pass"]==j and z["iter"]==x["offset"]]
        assert row["score"]==x["after"] and row["other"]==x["other"] and row["force"]==x["force"]
    def profile(folder):
        field=table(folder,"groups")
        result=[]
        for k,(g,f) in enumerate(zip(table(folder,"gas"),table(folder,"faces"),strict=True)):
            q=material(g)
            result.append(dict(T=g["T"],rho=g["rho"],u=f["u"],e=q["e"],h2=q["h2"],
                               lw=field[6*k+2]["E"],flux=field[6*k+2]["F"]))
        return result
    ref,candidate=map(profile,(direct,trial))
    differences={}
    for key in ref[0]:
        delta=max(abs(a[key]-b[key]) for a,b in zip(ref,candidate,strict=True))
        differences[key]=delta
        differences[key+"_relative"]=delta/max(abs(x[key]) for x in ref)
    return dict(step=n,dt=last["dt"],direct=sum(int(x["iter"]) for x in before),
                sweep=last["work"],angular=sum(int(x["sweeps"]) for x in switches),
                predictor=sum(int(x["offset"]) for x in switches),whole=last["whole"],
                L_relative=last["L"]/before[-1]["L"]-1,**differences)


def window(base,run,path,out):
    meta=tomllib.loads((path/"parent.toml").read_text())
    assert meta==dict(first=148,last=175,sha256=digest(run/"step-147/checkpoint/state.toml"),
                      predictor=digest(Path("test/ion_lw_sweep.jl")),
                      window=digest(Path("test/ion_lw_window.jl")))
    pulse=path/"bright"
    strict=path.parent/"bright"
    for file in (*FILES,"start","bath"):
        assert (pulse/(file+".csv")).read_bytes()==(strict/(file+".csv")).read_bytes(),file
    assert table(strict,"input")==table(base/"weak/strict","input")
    assert all(row["sweeps"]==0 for row in table(pulse,"sweep"))
    folders=tuple((path if n>=148 else run)/f"step-{n}" for n in range(1,176))
    steps=replay(base,run,folders)
    rows=[compare(run/f"step-{n}",folders[n-1],n,steps[n-1]) for n in range(148,176)]
    save(out,rows)
    print("Window",sum(x["direct"] for x in rows),sum(x["sweep"] for x in rows),
          max(x["h2"] for x in rows),max(x["lw_relative"] for x in rows),flush=True)


def check(base,run,pairs,out):
    with (pairs/"timings.csv").open() as f:
        times=list(csv.DictReader(f))
    steps=list(dict.fromkeys(int(x["n"]) for x in times))
    assert len(times)==2*len(steps)
    results=[]
    for i,n in enumerate(steps):
        r=one(base,run,pairs,n)
        r["warm"]=int(i>0)
        for mode in ("direct","sweep"):
            x,=[x for x in times if int(x["n"])==n and x["mode"]==mode]
            for key in ("time","bytes","compile_time"):
                r[mode+"_"+key]=float(x[key])
                assert math.isfinite(r[mode+"_"+key]) and r[mode+"_"+key]>=0
        print(n,r["direct"],r["sweep"],r["angular"],r["h2"],r["lw_relative"],flush=True)
        results.append(r)
    save(out,results)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5 or Path(sys.argv[3]).name not in ("paired","window"):
        raise SystemExit("Expected ORIGINAL_BASE C10 paired|window OUTPUT.csv")
    func=window if Path(sys.argv[3]).name=="window" else check
    func(*map(Path,sys.argv[1:]))
