"""Check native LW experiments, including fully logged temporal retries."""
from itertools import groupby
from pathlib import Path
import sys
import tomllib

from check_lw_chain import rows, solve_block
from check_stream_lw_blocks import check
from check_lw_convergence import comparison, native
from check_lw_moments import write_rows
from cloud_retry_cost import GAMMA, C2


def check_step(trial, budget, step, state, material, final, checks):
    assert [r["theta"] for r in material] == sorted(r["theta"] for r in material)
    assert {r["theta"] for r in material} == {"0.5","1.0"}
    work, gmres = 0, 0
    for m in material:
        i = int(m["solve"])
        stage = m["theta"]
        root = (step["step"],str(i),"recorded")
        assert (m["step"],m["solve"]) == root[:2]
        assert float(m["dt"]) == float(step["dt"])*(GAMMA if stage=="0.5" else C2)
        start = "recorded"
        if stage=="1.0":
            initial, _ = solve_block(trial/f"initial-{i}",budget)
            assert list(initial)==[root] and initial[root]["status"]=="resolved"
            start = "midpoint"
        gmres += int(m["gmres"])
        count = int(m["niters"])
        for p in range(1,budget+1):
            v = next(checks)
            assert (v["step"],v["solve"],v["theta"]) == (*root[:2], stage)
            assert int(v["pass"])==p and m["niters"]==v["before"]
            directory = trial if p==1 else trial/f"repeat-{i}-{p}"
            corrected = final if p==1 else solve_block(directory,budget)[0]
            entry = corrected[(*root[:2],start)]
            assert entry["theta"]==stage and entry["status"]=="resolved"
            post, cells = solve_block(directory/f"check-{i}",0)
            assert list(post)==[root] and post[root]["theta"]==stage
            assert v["status"]==post[root]["status"]
            count += int(v["after"])
            gmres += int(v["gmres"])
            assert 0 < int(v["after"]) <= count <= budget
            if v["status"]=="resolved":
                break
            start = "recorded"
        else:
            raise AssertionError("Unresolved full solve")
        work += count
    assert work == int(step["niters"]) and gmres == int(step["gmres"])
    # The last completed BDF check must describe the published state.
    if state is not None:
        assert [float(row["E"]) for row in cells[root]] == state["E_3"]
        assert [float(row["F"]) for row in cells[root]] == state["F_3"][1:]


def differences(state, ref):
    return [dict(field=row["field"], index=row["index"], r_cm=row["r_cm"],
                 native=row["coarse_value"], original=row["fine_value"],
                 max_abs=row["max_abs"], over_reference_peak=row["over_fine_peak"],
                 volume_ratio=row["volume_ratio"])
            for row in comparison([state,ref])]


def audit(config, original, trial, *, synthetic=False, early=frozenset()):
    return audit_solver(tomllib.loads(config.read_text())["solver"],original,trial,
                        synthetic=synthetic,early=early)


def audit_solver(solver, original, trial, *, synthetic=False, early=frozenset(), attempts=None):
    steps = rows(trial/"steps.csv")
    if synthetic:
        assert len(steps)==1 and steps[0]["step"]=="171"
    restarts = rows(trial/"restart.csv")
    assert solver["newton_tol"] == 1e-6
    budget = solver["newton_max_iter"]
    _,final,_ = check(trial,None,solver["newton_tol"],"Val{:response}()",budget=budget,early=early)
    checks = iter(rows(trial/"verification.csv"))
    material = rows(trial/"material.csv")
    assert len(material) == len(final) > 1
    assert [int(r["solve"]) for r in material] == list(range(1,len(material)+1))
    groups = groupby(material,lambda r:r["step"])
    records = []
    first = int(steps[0]["step"])
    for k,(step,restart,(number,group)) in enumerate(zip(steps,restarts,groups,strict=True),first):
        assert restart["step"] == step["step"] == number == str(k)
        assert restart["newton_rejections"] == "0"
        cfg, clock, state = native(trial,k,synthetic=synthetic)
        assert clock == (float(step["time"]),float(step["time_lo"]))
        if attempts is None:
            assert restart["error_rejections"] == "0"
            check_step(trial,budget,step,state,list(group),final,checks)
        else:
            tries=attempts[number]
            assert int(restart["error_rejections"]) == len(tries)-1
            for attempt in tries:
                part=[next(group) for _ in range(attempt["solves"])]
                check_step(trial,budget,attempt,state if attempt["accepted"] else None,
                           part,final,checks)
            assert next(group,None) is None
        other, end, ref = native(original,k,synthetic=synthetic)
        assert cfg == other and state["r"] == ref["r"]
        if k==first:
            assert clock == end
        if clock == end:
            for row in differences(state,ref):
                records.append(dict(step=k,**row) if len(steps)>1 else row)
    assert next(checks,None) is None
    return records


if __name__=="__main__":
    synthetic = sys.argv[1:2]==["--pulse"]
    if synthetic:
        del sys.argv[1]
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Enable assertions and supply [--pulse] CONFIG ORIGINAL TRIAL OUTPUT")
    write_rows(Path(sys.argv[4]),audit(*map(Path,sys.argv[1:4]),synthetic=synthetic))
