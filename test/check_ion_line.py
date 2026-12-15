"""Separate a solver change from the effect of H₂ iteration at a shared clock.

Usage: check_ion_line.py RUN PREFIX TRIAL PROBE|--secant STEP OUTPUT
For secant archives the archived method runs first. Compare both
checkpoints using the same Picard-to-secant order as for older runs.
"""
from pathlib import Path
import math
import subprocess
import sys

from check_line_sequence import closure
from check_radiation_trace import rows,save
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config,differences,read
from refinement_cost import stamp


def profiles(tag,t,a,b):
    assert a.keys()==b.keys() and a["r"]==b["r"]
    low=(a["ir_lo"],b["ir_lo"]) if "ir_lo" in a else None
    for name,x in a.items():
        yield dict(pair=tag,**differences(t[0],name,x,b[name],low if name in ("E","E_1") else None))


def check(root,prefix,trial,probe,k,out):
    pinned_provenance(root,prefix/"prefix.sha256",[k-1,k])
    baseline=root/"ck"/f"ck_{k:09d}.h5"
    cfg,t,x=read(baseline,precise=True)
    original=rows(prefix/"solver.csv")[k-1]
    assert t==stamp(original,"time") and k==int(original["step"])
    def at_step(file):
        return [r for r in rows(trial/file) if int(r["step"])==k]
    log=at_step("comparison.csv")
    stages=at_step("closure.csv")
    assert len(stages)==4 and len(log)==2
    if probe is None:
        # For a secant archive the unmodified replay comes first.
        assert checkpoint_config(cfg)["solver"]["h2_iteration"]=="secant"
        assert [r["trial"] for r in log]==["true","false"]
        log.reverse()
        stages=stages[2:]+stages[:2]
    states=[]
    for j,(name,mode,r) in enumerate(zip(("candidate","trial"),("picard","secant"),log,strict=True)):
        config,u,y=read(trial/f"{name}-{k}.h5",precise=True)
        expected=checkpoint_config(cfg)
        expected["solver"]["h2_iteration"]=mode
        assert expected==checkpoint_config(config)
        assert int(r["step"])==k and r["trial"]==str(bool(j)).lower()
        assert r["matched"]=="true" and stamp(r,"time")==u==t
        assert r["dt"]==original["dt_s"]
        pair=stages[2*j:2*j+2]
        for s,key in zip(pair,("midpoint","endpoint"),strict=True):
            assert s["trial"]==r["trial"] and int(s["step"])==k and s["stage"]==key
            assert s["solves"]==r[key]
        for key,target in (("gmres","gmres"),("newton","niters"),("predictions","predictions")):
            assert sum(int(a[key]) for a in pair)==int(r[target])
        assert closure(pair,float(r["dt"]),expected["solver"]["h2_coupling_tol"])[1]==float(r["escaped_erg"])
        for field,key in (("T","max_dT"),("rho","max_drho"),("u","max_du")):
            assert max(abs(a-b) for a,b in zip(x[field],y[field],strict=True))==float(r[key])
        assert max(abs(a-b) for field in x if field.startswith("x_chem_")
                   for a,b in zip(x[field],y[field],strict=True))==float(r["max_dx"])
        states.append(y)
    if probe is None:
        assert x==states[1] and log[1]["exact"]=="true"
        subprocess.run(["h5diff","-q",baseline,trial/f"trial-{k}.h5"],check=True)
        assert log[0]["predictions"]=="0" and int(log[1]["predictions"])>0
        assert original["rejected_newton"]==original["rejected_error"]=="0"
        for r in log:
            assert int(r["rejections"])==0
            assert int(r["transfers"])==2+int(r["midpoint"])+int(r["endpoint"])
        for key,target in (("newton","niters"),("gmres","gmres"),("error_estimate","err_est")):
            assert original[key]==log[1][target]
        assert int(original["h2_transfers"])+int(original["h2_reuses"])==int(log[1]["transfers"])
        out.mkdir()
        save(out/"profiles.csv",list(profiles("iteration",t,*states)))
        return
    # Independent replay using the original solver and a signed mask hook.
    subprocess.run(["h5diff","-q",probe/f"trial-{k}.h5",trial/f"candidate-{k}.h5","/state"],check=True)
    p,=rows(probe/"sequence.csv")
    for left,right in (("gmres","gmres"),("transfers","transfers"),("accepted_newton","niters"),
                       ("err_est","err_est"),("dt_s","dt"),("escaped_erg","escaped_erg")):
        assert p[left]==log[0][right]
    events=rows(probe/"events.csv")
    for e in events:
        d,r,w,scale,cap=map(float,(e[key] for key in ("d","r","weight","scale","cap")))
        assert 50<d<math.inf and r<0 and 0<=w<1
        assert w*abs(r)/(scale if scale>0 else 1)==float(e["merit"])<=cap
        assert 1<=int(e["s"])<=6 and 1<=int(e["k"])<=len(x["rho"])
    assert events
    out.mkdir()
    save(out/"profiles.csv",[*profiles("mask",t,x,states[0]),*profiles("iteration",t,*states)])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    root,prefix,trial=map(Path,sys.argv[1:4])
    probe=None if sys.argv[4]=="--secant" else Path(sys.argv[4])
    check(root,prefix,trial,probe,int(sys.argv[5]),Path(sys.argv[6]))
