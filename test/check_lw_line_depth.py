"""Verify the coupled H₂ predictor and the unchanged radiation and stage checks."""
from decimal import localcontext
import math
from pathlib import Path
import subprocess
import sys

from check_guarded_lw import checkpoint_config, contract, costs, digest, native, permissions, rows, save
from check_integrated_lw import accumulated
from check_lw_native import audit_solver
from check_lw_stage_energy import inspect
from cloud_line_budget import line_energy
from cloud_line_work import depth_rows, forecast_stage
from cloud_retry_cost import GAMMA, C2

SCRIPTS=Path(__file__).resolve().parents[1]/"scripts"


def closure(run,solver,depth,*,attempts=None):
    # Each row describes one complete gas solve and its fresh line sweep.
    hist=iter(depth_rows(run))
    work=iter(rows(run/"material.csv"))
    checks=iter(rows(run/"verification.csv"))
    pairs=zip(rows(run/"steps.csv"),rows(run/"restart.csv"),strict=True)
    if attempts is not None:
        # The per-step transfer total is verified across all attempts.
        pairs=((s,None) for group in attempts.values() for s in group)
    for s,restart in pairs:
        k=s["step"]
        dt=float(s["dt"])
        nt=ng=count=0
        last=[]
        for name,theta,fraction in (("midpoint","0.5",GAMMA),("endpoint","1.0",C2)):
            stage=[]
            while not stage or stage[-1]["accepted"]!="true":
                r,m,v=next(hist),next(work),next(checks)
                for entry in (r,m,v):
                    assert entry["step"]==k and entry["theta"]==theta
                assert m["dt"]==r["dt"] and float(r["dt"])==dt*fraction
                assert v["pass"]=="1" and v["status"]=="resolved" and v["solve"]==m["solve"]
                assert int(r["niters"])==int(m["niters"])+int(v["after"])
                gm=int(stage[-1]["gmres"]) if stage else 0
                assert int(r["gmres"])==gm+int(m["gmres"])+int(v["gmres"])
                assert len(r["vector"])==100 and 0<float(r["escaped"])<math.inf
                stage.append(r)
            # Check projection orthogonality, admissible history, original
            # closure criteria and a final solve without extrapolation.
            forecast_stage(stage,solver,active=depth==2)
            z=stage[-1]
            last.append(dict(z,stage=name))
            nt+=int(z["newton"])
            ng+=int(z["gmres"])
            count+=len(stage)
            if restart is None and not s["accepted"]:
                continue
            yield dict(depth=depth,step=k,stage=name,solves=len(stage),
                       newton=z["newton"],gmres=z["gmres"],
                       one=sum(a["depth"]=="1" for a in stage),
                       two=sum(a["depth"]=="2" for a in stage),
                       first=stage[0]["thermal"],zone=stage[0]["thermal_zone"],
                       thermal=z["thermal"],relative=z["relative"],gas=z["ratio"],
                       held=z["held"],escaped=z["escaped"])
        assert nt==int(s["niters"]) and ng==int(s["gmres"])
        if restart is None:
            assert count==s["solves"]
        else:
            assert count+2==int(restart["transfers"])+int(restart["reuses"])
        assert max(float(z[key]) for z in last for key in ("relative","thermal"))==float(s["balance"])
    assert next(hist,None) is next(work,None) is next(checks,None) is None


def profiles(ref,run,steps,depth):
    for k in steps:
        a,t,x=native(ref,k)
        b,u,y=native(run,k)
        assert a==b and t==u and x.keys()==y.keys() and x["r"]==y["r"]
        expected=contract(ref,k,False)
        expected["trial"]["lw_budget_source"]=dict(
            depth=depth,driver=digest(SCRIPTS/"lw_line_depth.jl"),
            predictor=digest(SCRIPTS/"h2_depth.jl"))
        expected["lw_budget"]=accumulated(run,k)
        assert contract(run,k,False)==expected
        if depth==1:
            assert x==y
            path=f"checkpoint-{k}/stream.h5"
            for key in ("angular_sha256","bath","h","q","χ","step"):
                subprocess.run(["h5diff","-q",ref/path,run/path,key,key],check=True)
            subprocess.run(["h5diff","-q",ref/f"step-{k}.h5",run/f"step-{k}.h5"],check=True)
        yield from field_errors(x,y,k,depth)


def field_errors(x,y,k,depth):
    for field,left in x.items():
        delta=[abs(i-j) for i,j in zip(left,y[field],strict=True)]
        assert all(map(math.isfinite,delta))
        i=max(range(len(delta)),key=delta.__getitem__)
        peak=max(map(abs,left))
        yield dict(depth=depth,step=k,field=field,index=i+1,reference=left[i],
                   trial=y[field][i],absolute=delta[i],peak=peak,
                   relative=delta[i]/peak if peak else "")


def step_work(depth,t,c,pair):
    dt=float(t["dt"])
    escape=line_energy("trbdf2",dt,pair,"escaped")
    assert escape==float(t["escaped_erg"])
    held=line_energy("trbdf2",dt,pair,"held")
    # The ledger adds the escaped luminosity. Replacing it by
    # the power used by the gas gives a diagnostic remainder.
    gap=escape-held
    remainder=float(t["imbalance"])-gap
    return dict(depth=depth,**c,dt=t["dt"],imbalance=t["imbalance"],
                held_erg=held,escape_minus_held_erg=gap,remainder_erg=remainder,
                error=t["err_est"])


def check(ref,base,out):
    steps=range(200,203)
    cfg=checkpoint_config(native(ref,200)[0])
    frames=rows(ref/"steps.csv")
    assert [int(x["step"]) for x in frames]==list(steps)
    stages,work,fields=[],[],[]
    for depth in (1,2):
        run=base/f"d{depth}"
        early,decisions=permissions(run,cfg)
        with localcontext() as ctx:
            ctx.prec=60
            assert len(list(inspect(run,"warm",cfg)))==len(early)==len(decisions)
        assert audit_solver(cfg["solver"],ref,run,early=early)
        pairs=iter(closure(run,cfg["solver"],depth))
        for s,t,c in zip(frames,rows(run/"steps.csv"),costs(run,steps),strict=True):
            assert all(s[k]==t[k] for k in ("step","time","time_lo","dt"))
            if depth==1:
                assert s==t
            pair=[next(pairs),next(pairs)]
            stages.extend(pair)
            work.append(step_work(depth,t,c,pair))
        assert next(pairs,None) is None
        fields.extend(profiles(ref,run,steps,depth))
    assert any(x["two"] for x in stages)
    out.mkdir()
    save(out/"stages.csv",stages)
    save(out/"work.csv",work)
    save(out/"profiles.csv",fields)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected ORIGINAL PAIRED_RUNS NEW_OUT")
    check(*map(Path,sys.argv[1:]))
