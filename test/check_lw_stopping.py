"""Replay a necessary test for relaxing the LW correction norm. No state edits."""
from collections import defaultdict
import math
from pathlib import Path
import sys

from check_lw_chain import rows, solve_block
from check_mixed_lw import band, mixed_contract, save


def proposals(path, phase, material, coefficient, tol, chem):
    # Reconstruct the actual trial, positivity, individual residual norms
    # and next iterate. No comparison to the previous timestep is needed.
    last, solved = solve_block(path, 0 if phase=="verification" else 8)
    assert last.keys()==solved.keys()
    cells=iter(rows(path/"shells.csv"))
    for r in rows(path/"block.csv"):
        k=r["step"],r["solve"],r["start"]
        step,solve,start=k
        stage=material[step,solve]
        assert r["theta"]==stage["theta"]
        dt=stage["full_dt"]
        assert 0<float(stage["dt"])<=dt<math.inf
        now=[next(cells) for _ in range(100)]
        # f_sh <= 1. At fixed material this bounds the log-survival
        # difference for the proposed update and for the full correction.
        def dose(ref,field):
            return dt*coefficient*max(abs(float(a["E"])-float(b[field]))
                                      for a,b in zip(now,ref,strict=True))
        predicted=dose(now,"trial_E")
        remaining=dose(solved[k],"E")
        residual=max(float(r[c]) for c in ("energy","flux","gap"))
        feasible=int(r["failures"])==0 and int(r["negative"])==0
        enabled=feasible and residual<=tol and predicted<=chem
        exposure=dt*coefficient*max(max(float(c["E"]),float(c["trial_E"])) for c in now)
        # Offline only. Both gas changes use identical material and
        # acoustic scales relative to the same initial state.
        gas_bound=float(r["gas_change"])+float(last[k]["gas_change"])
        yield dict(step=int(step),solve=int(solve),phase=phase,iteration=int(r["iter"]),
                   dt=dt,residual=residual,correction=float(r["delta"]),
                   predicted=predicted,remaining=remaining,exposure=exposure,
                   gas_bound=gas_bound,feasible=int(feasible),
                   candidate=int(enabled),update=int(r["status"]=="update"))
    assert next(cells,None) is None


def replay(path, coefficient, tol, chem):
    stages=rows(path/"material.csv")
    duration={r["step"]:float(r["dt"]) for r in rows(path/"steps.csv")}
    material={(r["step"],r["solve"]):dict(r,full_dt=duration[r["step"]]) for r in stages}
    checks=rows(path/"verification.csv")
    assert len(material)==len(stages)
    assert [(r["step"],r["solve"]) for r in checks if r["status"]=="resolved"]==list(material)
    def load(folder,phase):
        yield from proposals(folder,phase,material,coefficient,tol,chem)
    yield from load(path,"prediction")
    for r in checks:
        folder=path
        if r["pass"]!="1":
            folder=path/("repeat-"+r["solve"]+"-"+r["pass"])
            yield from load(folder,"repeat")
        elif r["theta"]=="1.0":
            yield from load(path/("initial-"+r["solve"]),"initial")
        probe=folder/("check-"+r["solve"])
        if r["status"]=="resolved":
            yield from load(probe,"verification")
        else:
            # The failed check has no endpoint of its own. Verify
            # that its exact trial is the first row of the repeat.
            assert r["status"]=="budget" and r["pass"]=="1"
            repeat=path/("repeat-"+r["solve"]+"-2")
            solve_block(probe,0)
            assert rows(probe/"shells.csv")==rows(repeat/"shells.csv")[:100]


def summarize(name, data, chem, tol):
    groups=defaultdict(list)
    for r in data:
        groups[r["step"],r["solve"],r["phase"]].append(r)
    # Count each block at most once. A skipped update could also
    # avoid the next linear test, but never the current one.
    candidates=[]
    saved=0
    for block in groups.values():
        assert not block[-1]["update"]
        for i,r in enumerate(block[:-1]):
            if r["candidate"]:
                saved+=len(block)-i-1
                candidates.append(r)
                break
    updates=[r for r in data if r["update"]]
    assert updates
    # Conservative offline screen for the material predictor alone.
    # Never relax the final check or the recovery after a failed check.
    predictions=[r for r in candidates if r["phase"]=="prediction"]
    weak=[r for r in predictions if r["exposure"]<=chem]
    quiet=[r for r in weak if r["gas_bound"]<=tol]
    return dict(sample=name,blocks=len(groups),tests=len(data),updates=len(updates),
                small_dose=sum(r["predicted"]<=chem for r in updates),
                largest_dose=max(r["predicted"] for r in updates),
                candidates=len(candidates),tests_saved=saved,
                largest_remaining=max((r["remaining"] for r in candidates),default=0.),
                sum_remaining=math.fsum(r["remaining"] for r in candidates),
                weak_predictions=len(weak),quiet=len(quiet),
                min_exposure=min((r["exposure"] for r in predictions),default=None),
                max_exposure=max((r["exposure"] for r in predictions),default=None),
                gas_max=max((r["gas_bound"] for r in weak),default=0.),
                predicted_sum=math.fsum(r["predicted"] for r in quiet),
                remaining_sum=math.fsum(r["remaining"] for r in quiet))


def audit(root,out):
    cfg=mixed_contract(200)[0].config
    g,coefficient=band(cfg["radiation"]["edges_ev"])
    assert g==3
    solver=cfg["solver"]
    tol,chem=solver["newton_tol"],solver["h2_coupling_tol"]
    assert tol==1e-6 and chem>0
    out.mkdir()
    summary=[]
    for name,path,first,end in (
            ("warm",root/"through210/native/trial",201,210),
            ("mixed",root/"transition/mixed/lw-trial/leg",231,234),
            ("quarter",root/"through210/pulse/quarter",171,171),
            ("pulse",root/"through210/pulse/full",171,171)):
        data=[r for r in replay(path,coefficient,tol,chem) if first<=r["step"]<=end]
        assert {r["step"] for r in data}==set(range(first,end+1))
        summary.append(summarize(name,data,chem,tol))
        if name in ("quarter","pulse"):
            assert summary[-1]["weak_predictions"]==0
        else:
            assert summary[-1]["quiet"]>0
            assert max(summary[-1][k] for k in ("predicted_sum","remaining_sum"))<chem
        save(out/(name+".csv"),data)
    save(out/"summary.csv",summary)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected RESTART NEW_DIRECTORY")
    audit(*map(Path,sys.argv[1:]))
