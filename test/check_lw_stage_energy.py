"""Verify every attempted LW prediction against the recorded live stage."""
from pathlib import Path
import subprocess
import sys
from decimal import localcontext

from check_guarded_lw import contract, native, digest, rows, save
from compare_cloud_states import checkpoint_config
from check_lw_exchange import C, K, band, close, indexed, tail

RANGES={"warm":range(200,203),"mixed":range(231,235),"pulse":range(171,172)}


def compare(ref,run,case):
    # No extra veto expected for these particular histories. Compare the
    # actual checkpoint payloads even when metadata affects file size.
    pulse=case=="pulse"
    logs=lambda p:{f.relative_to(p) for f in p.rglob("*.csv")
                   if f.stem not in ("cost","writes","restart","stage-energy")}
    files=logs(ref)
    assert files==logs(run)
    for name in files:
        assert (ref/name).read_bytes()==(run/name).read_bytes(),name
    steps=RANGES[case]
    for n,x,y in zip(steps,rows(ref/"restart.csv"),rows(run/"restart.csv"),strict=True):
        assert x==dict(y,bytes=x["bytes"]) if "bytes" in x else x==y
        assert int(x["step"])==n
        a=contract(ref,n,pulse)
        name="lw_stage_energy.jl"
        a["methods"][name]=digest(Path(__file__).resolve().parents[1]/"scripts"/name)
        a["trial"]["lw_stage_energy"]=True
        assert contract(run,n,pulse)==a
        payload=native(run,n,synthetic=pulse)
        assert payload==native(ref,n,synthetic=pulse)
        cfg=payload[0]
        def same(file,field=None):
            args=[ref/file,run/file]
            if field:
                args.extend([field,field])
            subprocess.run(["h5diff","-q",*args],check=True)
        same(f"step-{n}.h5")
        stem="synthetic" if pulse else "checkpoint"
        for key in ("angular_sha256","bath","h","q","χ","step"):
            same(f"{stem}-{n}/stream.h5",key)
    return checkpoint_config(cfg)


def inspect(run,case,cfg,*,initial_energy=None,solve_dt=None):
    g,factor=band(cfg["radiation"]["edges_ev"])
    assert g==3
    tol=cfg["solver"]["newton_tol"]
    chem=cfg["solver"]["h2_coupling_tol"]
    decisions=indexed(run/"decisions.csv","step","solve","iter")
    stages=indexed(run/"material.csv","step","solve")
    shells=indexed(run/"shells.csv","step","solve","iter","k")
    full={r["step"]:float(r["dt"]) for r in rows(run/"steps.csv")}
    energy=iter(rows(run/"stage-energy.csv"))
    used=[0.]*100 if initial_energy is None else list(initial_energy)
    assert len(used)==100 and all(0<=a<=tol for a in used)
    for key,choice in decisions.items():
        step,solve,it=key
        theta=float(stages[step,solve]["theta"])
        dt=full[step] if solve_dt is None else solve_dt[step,solve]
        ok=choice["accepted"]=="true"
        proposed=[]
        exposure=[]
        for i in range(100):
            k=str(i+1)
            r=next(energy)
            assert tuple(r[q] for q in ("step","solve","iter","k"))==(*key,k)
            assert r["accepted"]==choice["accepted"] and theta==float(r["theta"])
            close(float(r["dt"]),dt)
            for field in ("T","x2"):
                old,new=(float(r[field+s]) for s in ("_old","_trial"))
                close(float(r[field]),theta*new+(1-theta)*old)
            T,x2=float(r["T"]),float(r["x2"])
            assert 10<=T<=1e4 and 0<=x2<=1
            s=shells[(*key,k)]
            a,b=float(s["E"]),float(s["trial_E"])
            exposure.append(dt*factor*max(a,b))
            cost=C/(factor*float(tail(0,T)))
            change=dt*factor*abs(a-b)*x2/2*cost/(K*T)
            close(change,float(r["increment"]))
            proposed.append(change)
            if ok:
                used[i]+=change
            close(used[i],float(r["running"]))
        close(max(exposure),float(choice["exposure"]))
        assert max(used)<=tol
        assert ok==(case!="pulse")==(max(exposure)<=chem)
        yield dict(case=case,step=step,solve=solve,iteration=it,accepted=ok,
                   exposure=max(exposure),largest=max(proposed),
                   cumulative=max(used),shell=used.index(max(used))+1 if any(used) else "")
    assert next(energy,None) is None


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected REF RUN CASE NEW_CSV")
    ref,run,case,out=sys.argv[1:]
    cfg=compare(Path(ref),Path(run),case)
    with localcontext() as ctx:
        ctx.prec=60
        data=list(inspect(Path(run),case,cfg))
    assert len(data)==dict(warm=28,mixed=9,pulse=4)[case]
    save(Path(out),data)
    print(data[-1])
