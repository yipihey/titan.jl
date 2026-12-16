"""Check a single native LW experiment with no rejected attempts."""
from pathlib import Path
import sys
import tomllib

from check_lw_chain import rows, solve_block
from check_lw_convergence import comparison, native
from check_lw_moments import write_rows
from cloud_retry_cost import GAMMA, C2


def audit(config, original, trial):
    step, = rows(trial/"steps.csv")
    restart, = rows(trial/"restart.csv")
    k = int(step["step"])
    assert restart["step"] == step["step"]
    assert restart["error_rejections"] == restart["newton_rejections"] == "0"
    cfg, clock, state = native(trial,k)
    other, end, ref = native(original,k)
    assert cfg == other and clock == end and state["r"] == ref["r"]
    assert clock == (float(step["time"]),float(step["time_lo"]))
    solver = tomllib.loads(config.read_text())["solver"]
    assert solver["newton_tol"] == 1e-6
    budget = solver["newton_max_iter"]
    final, _ = solve_block(trial,budget)
    checks = iter(rows(trial/"verification.csv"))
    material = rows(trial/"material.csv")
    assert len(material) == len(final) > 1
    assert [r["theta"] for r in material] == sorted(r["theta"] for r in material)
    assert {r["theta"] for r in material} == {"0.5","1.0"}
    work, gmres = 0, 0
    for i, m in enumerate(material,1):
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
    assert next(checks,None) is None
    assert work == int(step["niters"]) and gmres == int(step["gmres"])
    # The last completed BDF check must describe the published state.
    assert [float(row["E"]) for row in cells[root]] == state["E_3"]
    assert [float(row["F"]) for row in cells[root]] == state["F_3"][1:]
    return [dict(field=row["field"], index=row["index"], r_cm=row["r_cm"],
                 native=row["coarse_value"], original=row["fine_value"],
                 max_abs=row["max_abs"], over_reference_peak=row["over_fine_peak"],
                 volume_ratio=row["volume_ratio"])
            for row in comparison([state,ref])]


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Enable assertions and supply CONFIG ORIGINAL TRIAL OUTPUT")
    write_rows(Path(sys.argv[4]),audit(*map(Path,sys.argv[1:4])))
