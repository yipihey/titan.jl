"""Audit an experimental LW predictor, retaining strict post-Newton checks."""
from collections import Counter, defaultdict
import math
from pathlib import Path
import re
import subprocess
import sys
import tomllib
from types import SimpleNamespace

from check_lw_native import audit as check_native, native, rows
from check_ir_mixed_trial import audit as check_mixed
from check_scatter_window import clock, digest, save
from check_mixed_lw import response
from compare_cloud_states import checkpoint_config
from lw_budget import band


def close(x,y):
    # Stage durations divide out a rounded TR or BDF coefficient.
    # The remaining factors are direct floating point products.
    assert math.isclose(x,y,rel_tol=16*math.ulp(1.)),(x,y)


def permissions(path,cfg,*,initial_dose=0.,solve_dt=None):
    solver=cfg["solver"]
    tol,chem=solver["newton_tol"],solver["h2_coupling_tol"]
    g,C=band(cfg["radiation"]["edges_ev"])
    assert g==3 and chem==tol==1e-6
    decisions=iter(rows(path/"decisions.csv"))
    changes=iter(rows(path/"sensitivity.csv") if (path/"sensitivity.csv").exists() else [])
    durations={r["step"]:float(r["dt"]) for r in rows(path/"steps.csv")}
    cells=iter(rows(path/"shells.csv"))
    accepted=set()
    assert 0<=initial_dose<=chem
    total=initial_dose
    summaries=[]
    for r in rows(path/"block.csv"):
        step,solve,start,it=(r[k] for k in ("step","solve","start","iter"))
        zone=[next(cells) for _ in range(100)]
        vals=[(float(q["E"]),float(q["trial_E"])) for q in zone]
        delta=float(r["delta"])
        if (delta<=tol or max(float(r[k]) for k in ("energy","flux","gap"))>tol or
                int(r["failures"]) or min(b for _,b in vals)<=0):
            continue
        d=next(decisions)
        assert (d["step"],d["solve"],d["iter"])==(step,solve,it)
        dt=durations[step] if solve_dt is None else solve_dt[step,solve]
        exposure=dt*C*max(max(a,b) for a,b in vals)
        dose=dt*C*max(abs(a-b) for a,b in vals)
        for name,x in (("dt",dt),("delta",delta),("exposure",exposure),("dose",dose)):
            close(float(d[name]),x)
        eligible=d["eligible"]=="true"
        # A temperature veto may only turn the test off.
        allowed=max(exposure,total+dose)<=chem
        assert not eligible or allowed
        metrics={}
        ok=False
        if eligible:
            state=[next(changes) for _ in range(100)]
            for k,q in enumerate(state,1):
                assert (q["step"],q["solve"],q["iter"],int(q["k"]))==(step,solve,it,k)
                assert all((q[name]=="")==(k==1) for name in ("impulse","motion"))
            for name in ("matter","energy","motion","impulse","gap","failures"):
                values=[float(q[name]) for q in state if q[name]!=""]
                assert all(0<=v<math.inf for v in values)
                metrics[name]=max(values)
            ok=max(metrics.values())<=tol
        assert d["accepted"]==str(ok).lower()
        if ok:
            total+=dose
            accepted.add((step,solve,start,int(it)))
        close(total,float(d["running"]))
        summaries.append(dict(step=step,solve=solve,iteration=it,delta=delta,exposure=exposure,
            dose=dose,running=total,accepted=ok,
            **{key:metrics.get(key,"") for key in ("energy","matter","impulse","motion","gap")}))
    assert next(changes,None) is next(decisions,None) is next(cells,None) is None
    assert summaries and total<=chem
    return accepted,summaries


def contract(path,k,pulse):
    name="synthetic" if pulse else "checkpoint"
    file=path/f"{name}-{k}"/"stream.h5"
    text=subprocess.check_output(["h5dump","-y","-d","/contract",file],text=True)
    value,=re.findall(r"DATA \{\n(.*?)\n\s*\}",text,re.S)
    return checkpoint_config(value)


def profiles(base,trial,steps,pulse):
    # Compare the native arrays, including populations, at equal times.
    for k in steps:
        cfg,t,a=native(base,k,synthetic=pulse)
        other,end,b=native(trial,k,synthetic=pulse)
        assert cfg==other and a["r"]==b["r"] and a.keys()==b.keys()
        expected=contract(base,k,pulse)
        if "last_step" in expected["trial"]:
            expected["trial"]["last_step"]=steps[-1]
        name="lw_predictor_guard.jl"
        expected["methods"][name]=digest(Path(__file__).resolve().parents[1]/"scripts"/name)
        expected["trial"]["lw_prediction_dose"]=True
        assert contract(trial,k,pulse)==expected
        if t!=end:
            continue
        # Rebuild the inclusive H₂ column, Doppler width and shielding
        # separately from each accepted state. This is an endpoint rate
        # comparison. It does not assume constant intensity in time.
        for state in (a,b):
            snap=SimpleNamespace(state=state,config=checkpoint_config(cfg))
            state["k_LW"]=[c*e for c,e in zip(response(snap),state["E_3"],strict=True)]
        for field in a:
            x,y=a[field],b[field]
            error=[abs(v-u) for u,v in zip(x,y,strict=True)]
            i=max(range(len(error)),key=error.__getitem__)
            peak=max(map(abs,x))
            yield dict(step=k,field=field,index=i+1,original=x[i],guarded=y[i],
                       absolute=error[i],peak=peak,relative=error[i]/peak if peak else "")


def costs(path,steps,*,attempts=None):
    tests=Counter()
    for block in path.rglob("block.csv"):
        tests.update(int(r["step"]) for r in rows(block))
    checked=defaultdict(list)
    for r in rows(path/"verification.csv"):
        checked[int(r["step"])].append(r)
    data={}
    # The restart byte count is file size. Report allocation bytes
    # and elapsed wall time from the step timer, applied last.
    for name in ("steps","restart","cost"):
        for r in rows(path/(name+".csv")):
            k=int(r["step"])
            if k in steps:
                data.setdefault(k,{}).update(r)
    for k in steps:
        r=data[k]
        assert checked[k] and tests[k]>0
        assert all(0<=float(v[z])<=1e-6 for v in checked[k] for z in ("trueres","dmax"))
        assert int(r["newton_rejections"])==0
        if attempts is None:
            assert int(r["error_rejections"])==0
        else:
            tries=attempts[str(k)]
            assert int(r["error_rejections"])==len(tries)-1
            # The ordinary log publishes the accepted Newton work and
            # inclusive GMRES work. Charge failed Newton work here too.
            r["niters"]=str(sum(t["niters"] for t in tries))
        assert 0<=float(r["balance"])<=1e-6
        assert float(r["compile"])>=0 and float(r["time"])>0
        yield dict(step=k,blocks=tests[k],joint=len(checked[k]),
            retries=sum(v["status"]!="resolved" for v in checked[k]),
            **{f:r[f] for f in ("niters","gmres","calls","transfers","escaped_erg",
                                "balance","time","compile","bytes","rss")})


def audit(config,base,trial,out,*,pulse=False):
    cfg=tomllib.loads(config.read_text())
    early,decisions=permissions(trial,cfg)
    selected=rows(trial/"steps.csv")
    original={r["step"]:r for r in rows(base/"steps.csv")}
    steps=[int(r["step"]) for r in selected]
    assert steps==list(range(steps[0],steps[-1]+1))
    # Validate the modified prediction traces as well as every
    # initialization, repeated pass and final verification of this run.
    outputs=check_native(config,base,trial,synthetic=pulse,early=early)
    assert outputs
    records=list(profiles(base,trial,steps,pulse))
    if pulse:
        assert not early and all(r["absolute"]==0 for r in records)
        for name in ("steps","material","block","verification","restart","input"):
            assert rows(base/(name+".csv"))==rows(trial/(name+".csv"))
    timing=[]
    for r,a,b in zip(selected,costs(base,steps),costs(trial,steps),strict=True):
        k=r["step"]
        old=original[k]
        matched=clock(old)==clock(r) and old["dt"]==r["dt"]
        assert a["step"]==b["step"]==int(k)
        for method,record in (("original",a),("guarded",b)):
            row=old if method=="original" else r
            timing.append(dict(method=method,matched=matched,clock=row["time"],clock_lo=row["time_lo"],
                               dt=row["dt"],**record))
    out.mkdir()
    save(out/"cost.csv",timing)
    save(out/"effects.csv",decisions)
    save(out/"profiles.csv",records)


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (6,8):
        raise SystemExit("Expected CONFIG ORIGINAL TRIAL NEW_DIR (pulse | warm | mixed SERIES LW_PROJECT)")
    cfg,base,trial,out=map(Path,sys.argv[1:5])
    mode=sys.argv[5]
    assert mode in ("warm","pulse","mixed")
    audit(cfg,base,trial,out,pulse=mode=="pulse")
    if mode=="mixed":
        series,project=map(Path,sys.argv[6:])
        last=int(rows(trial/"steps.csv")[-1]["step"])
        check_mixed(series,trial,230,last,out/"transport",lw_project=project,guarded=True)
