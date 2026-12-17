"""Check seeded line refreshes, energy quadrature and sensitivities on a single cloud step."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_growth_window import trajectory
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import read, checkpoint_config, differences
from compare_projection_window import records, save, summary
from native_collapse import verify_lines
from refinement_cost import stamp


def audit_stage(events, start, theta, scale, dt, tol, depth, reused=False):
    assert float(start["theta"])==theta and float(start["dt"])==dt*scale
    assert start["used"] in ("true","false")
    used=start["used"]=="true"
    assert not used or (theta==1 and start["seed"]!="native")
    assert int(start["transfers"])==int(not (reused or (start["seed"]=="mid" and used)))
    predicted=used
    assert events
    for i,r in enumerate(events,1):
        assert float(r["dt"])==dt*scale and int(r["solves"])==i
        assert r["predicted"]==str(predicted).lower()
        assert r["first_thermal"]==events[0]["thermal"]
        defects=[float(r[k]) for k in ("thermal","relative")]
        assert all(0<=v<math.inf for v in defects)
        small=max(defects)<=tol
        assert r["small"]==str(small).lower()
        assert (small and not predicted)==(i==len(events))
        assert r["accepted"]==str(i==len(events)).lower()
        assert r["method"] in ("fresh","secant","anderson")
        if r["method"]=="anderson":
            assert i>=3 and depth>=2
        predicted=r["method"]!="fresh"
        assert not predicted or (i>=2 and not small)
    return dict(events[-1],held_erg_s=events[-1]["held"],escaped_erg_s=events[-1]["escaped"])


def audit_step(r, starts, events, seed, depth, tol, cached=False):
    dt=float(r["dt_s"])
    assert int(r["reuses"])==int(cached)
    assert len(starts)==2 and all(s["seed"]==seed for s in starts)
    stages=[audit_stage([e for e in events if float(e["theta"])==theta],s,theta,scale,
                        dt,tol,depth,cached and theta==.5)
            for s,theta,scale in zip(starts,(.5,1.),(GAMMA,C2),strict=True)]
    assert len(events)==sum(int(s["solves"]) for s in stages)
    assert len(events)+sum(int(s["transfers"]) for s in starts)==int(r["transfers"])
    assert int(r["gmres"])==sum(int(s["gmres"]) for s in stages)
    assert int(r["accepted_newton"])==sum(int(s["newton"]) for s in stages)
    verify_lines(stages,{"h2_"+k:r[k] for k in ("held_erg","escaped_erg")},dt,tol)
    return stages


def check(root, trial, i):
    label=trial.name
    seed,depth,factor=label.split("-")
    assert seed in ("native","mid","tr") and min(int(depth),int(factor))>=1
    cfg=tomllib.loads((root/"config.toml").read_text())
    cfg["solver"]["h2_coupling_tol"]/=int(factor)
    tol=cfg["solver"]["h2_coupling_tol"]
    original=[r for r in records(root/"solver.csv") if int(r["step"]) in (i-1,i)]
    initial,stop=original
    dt=float(stop["dt_s"])
    base=root/"ck"/f"ck_{i-1:09d}.h5"
    end=trial/f"trial-{i}.h5"
    config,epoch,state=read(end,precise=True)
    assert checkpoint_config(config)==cfg and epoch==stamp(stop,"time")
    r,=records(trial/"sequence.csv")
    rad,=records(trial/"radiation.csv")
    cost,=records(trial/"cost.csv")
    assert all(int(item["step"])==i for item in (r,rad,cost))
    assert stamp(r,"time")==epoch and float(r["dt_s"])==dt==float(rad["dt_s"])
    assert not int(r["rejected_error"]) and not int(r["rejected_newton"])
    if factor=="1":
        trajectory(None,trial,i-1,initial,[stop],anchor=base,targets=[epoch])
    if label=="native-1-1":
        subprocess.run(["h5diff","-q",root/"ck"/f"ck_{i:09d}.h5",end],check=True)
        assert int(r["gmres"])==int(stop["gmres"]) and int(r["accepted_newton"])==int(stop["newton"])
    starts=list(records(trial/"initial.csv"))
    events=list(records(trial/"iterations.csv"))
    mid,last=audit_step(r,starts,events,seed,int(depth),tol)
    totals=summary(label,[dict(r,mode="trbdf2",absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])])
    first=next(r for r in events if float(r["theta"])==1)
    return (dict(**totals,seeded=starts[1]["used"],mid=mid["solves"],end=last["solves"],
                 newton=r["accepted_newton"],initial_end=first["thermal"],relative_end=first["relative"],
                 final_end=last["thermal"],compile_s=cost["compile_s"],allocated=cost["bytes"],
                 err_est=r["err_est"]),state,[r for r in events if float(r["theta"])==.5],epoch)


def measure(root, i, out, folders):
    meta=json.loads((root/"provenance.json").read_text())
    assert meta["git"]=="6607545c565d626c57a2536a90d3b4e5048c1388" and meta["threads"]=="1"
    assert not (root/"changes.patch").stat().st_size
    paths=[p for folder in folders for p in sorted(folder.iterdir()) if p.is_dir()]
    cases={p.name:check(root,p,i) for p in paths}
    assert len(cases)==len(paths) and "native-1-1" in cases
    delta=[]
    for label,(cost,state,midpoint,t) in cases.items():
        mode,depth,factor=label.split("-")
        native=f"native-{depth}-{factor}"
        if native in cases:
            assert midpoint==cases[native][2]
        for reference in dict.fromkeys(("native-1-1",native,"native-1-100")):
            if reference==label or reference not in cases:
                continue
            ref,a,_,epoch=cases[reference]
            assert t==epoch and a.keys()==state.keys() and a["r"]==state["r"]
            for k in a:
                low=(a["ir_lo"],state["ir_lo"]) if k in ("E","E_1") else None
                delta.append(dict(reference=reference,case=label,**differences(t[0],k,a[k],state[k],low)))
    out.mkdir()
    save(out/"cost.csv",(r[0] for r in cases.values()))
    save(out/"changes.csv",delta)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    root,i,out,*folders=sys.argv[1:]
    measure(Path(root),int(i),Path(out),list(map(Path,folders)))
