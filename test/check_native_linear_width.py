"""Verify the isolated 40 to 80 GMRES limit experiment at step 134."""
from pathlib import Path
import math
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require


def check_search(root):
    rows = read(root/"search.csv")
    start, *rejected, fallback = rows
    require(start["it"] == "1" and fallback["kind"] == "fallback" and len(rejected) == 12,
            "Expected the first rejected line search")
    trace = read(root/"retry134/corrections.csv")
    for a, b in zip((start, fallback), trace):
        require(a["gmres"] == b["gmres_total"] and a["alpha"] == b["alpha"] and
                a["zone"] == b["block"] and a["eq"] == b["row"], "Different Newton path")
    theta = float(read(root/"retry134/returns.csv")[0]["theta"])
    errors = []
    for r in rejected:
        require(r["it"] == "2" and r["kind"] == "newton" and
                (r["zone"], r["eq"]) == ("1", "10"), "Different peak")
        require(r["energy"] == r["trial_energy"] and r["masked"] == "true"
                and r["flux_mask"] == "false", "Unexpected constraint")
        require(float(r["after"]) > float(r["before"]) and
                float(r["without_after"]) < float(r["without_before"]), "Different descent")
        # First shell, fixed mesh, zero inner area. Isolate the mid-stage
        # power change at the outer face and report the unaccounted fraction.
        power = 4*math.pi*float(r["radius"])**2*theta*(float(r["trial_flux"])-float(r["flux"]))
        errors.append(abs((float(r["raw_trial"])-float(r["raw"]))/power-1))
    print(f"Maximum fractional difference from the LW face-power change {max(errors):.4g}")
    a, b = read(root/"paired.csv")
    require(a == start and all(b[k] == rejected[0][k] for k in
            ("it","alpha","before","without_before","gmres","energy","flux")),
            "Paired trial changed starting point or damping")
    require(b["energy"] == b["trial_energy"] and b["flux"] == b["trial_flux"]
            and float(b["after"]) < float(b["before"]), "Paired trial failed")
    free = read(root/"free.csv")
    require(free[0]["energy"] == start["energy"] and free[0]["flux"] == start["flux"]
            and free[-1]["masked"] == "false" and float(free[-1]["alpha"]) == 1/128
            and float(free[-1]["after"]) < float(free[-1]["before"]),
            "Different LW constraint control")
    print(f"Full merit reduction factor with paired correction {float(b['before'])/float(b['after']):.4g}")
    result, = read(root/"result.csv")
    pairs = read(root/"pairs.csv")
    updates = read(root/"updates.csv")
    passed = [int(r["it"]) for r in pairs if float(r["alternate"]) <= float(r["ls_thr"])]
    require(result["converged"] == "false" and len(updates) == int(result["niters"]) == 25
            and passed == list(range(2,8)) and pairs[0]["alternate"] == b["after"],
            "Different paired solve")
    last = updates[-1]
    require((last["block"], last["row"]) == ("28", "10") and
            float(last["residual"]) > 1e-6 > float(last["other"]), "Different final defect")
    print(f"Failed paired solve used {last['gmres_total']} GMRES iterations")


def verify(control, wide):
    cfg, trial = [tomllib.loads((p/"config.toml").read_text()) for p in (control, wide)]
    require(cfg["solver"]["gmres_max_iter"] == 40, "Wrong GMRES baseline")
    cfg["solver"]["gmres_max_iter"] = 80
    require(cfg == trial, "Unexpected configuration change")
    for name in ("boundary.toml", "diagnostics.csv", "conservation.csv", "export/frames.f32"):
        require((control/name).read_bytes() == (wide/name).read_bytes(), f"Changed {name}")
    first, second = [read(p/"solver.csv") for p in (control, wide)]
    for row, in (first, second):
        del row["wall_s"]
    require(first == second and first[0]["step"] == "134", "Different solver decisions")
    for step in (133, 134):
        file = f"ck/ck_{step:09d}.h5"
        for group in ("/state", "/controller", "/meta"):
            subprocess.run(["h5diff", "-q", control/file, wide/file, group], check=True)

    # If any solve used capacity beyond 40 the observer emits a second record
    # for that solve. The running total then cannot be the sum of record sizes.
    rows = read(wide/"linear.csv")
    total = 0
    for r in rows:
        k = int(r["k"])
        total += k
        require(0 < k <= 40 and total == int(r["total"]), "Exceeded 40 or missing record")
        require(0 <= float(r["relres"]) <= float(r["rtol"]) < 1 and
                0 < float(r["beta"]) < math.inf, "Missed linear residual target")
    require(total == int(first[0]["gmres"]), "Linear work mismatch")
    print(f"{len(rows)} solves with positive iterations, {total} iterations, "
          f"maximum {max(int(r['k']) for r in rows)}")


if __name__ == "__main__":
    root, = map(Path, sys.argv[1:])
    verify(root/"retry134", root/"width80")
    check_search(root)
