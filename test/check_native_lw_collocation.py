"""Reconstruct the collocation quadrature and check fixed-clock comparisons."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require
from check_native_lw_block import resolved
from cloud_prefix import valid_advance
from compare_cloud_states import read as state, checkpoint_config, compare
from lw_budget import band
from native_collapse import verify_lines


def evaluate(seed, path, count, start_step, duration):
    start = seed/f"ck/ck_{start_step:09d}.h5"
    header, clock, prev = state(start, precise=True)
    cfg = checkpoint_config(header)
    require(cfg == tomllib.loads((path/"config.toml").read_text())
            and cfg["solver"]["integrator"] == "trbdf2", "Unexpected solver configuration")
    require((path/"boundary.toml").read_bytes() == (seed/"boundary.toml").read_bytes(),
            "Different boundary")
    for group in ("state", "controller", "meta"):
        subprocess.run(["h5diff", "-q", start, path/"ck"/start.name, "/"+group], check=True)
    tol = cfg["solver"]["newton_tol"]
    group, factor = band(cfg["radiation"]["edges_ev"])
    require(group == 3, "Wrong LW group")
    cost = read(path/"solver.csv")
    dt = duration/count
    require(len(cost) == count, "Missing steps")
    lines = read(path/"h2_stages.csv")
    require(len(lines) == 2*count, "Unexpected transfer stage count")
    gamma = 2-math.sqrt(2)
    weights = (1/(2-gamma), (1-gamma)/(2-gamma))
    negative = 0
    dose = change = largest = peak = defect = 0.
    for i, (row, ledger, check) in enumerate(zip(cost, read(path/"conservation.csv"),
                                                read(path/"radiation_midpoints.csv"), strict=True)):
        require(row["mode"] == "trbdf2" and float(row["dt_s"]) == dt and
                int(row["rejected_newton"]) == int(row["rejected_error"]) == 0, "Unexpected retry")
        step = start_step+1+i
        require(int(row["step"]) == int(ledger["step"]) == int(check["step"]) == step and
                float(check["dt_s"]) == dt and check["retry"] == "false" and
                0 <= float(check["fraction"]) <= float(check["limit"]) == cfg["solver"]["dterr_rtol"],
                "Unexpected acoustic check")
        peak = max(peak, float(check["fraction"]))
        pair = lines[2*i:2*i+2]
        require([p["stage"] for p in pair] == ["midpoint","endpoint"] and
                all(int(p["step"]) == step for p in pair), "Stage mismatch")
        defect = max(defect, verify_lines(pair, ledger, dt, cfg["solver"]["h2_coupling_tol"]))
        ck = path/f"ck/ck_{step:09d}.h5"
        header, stop, fields = state(ck, precise=True)
        require(checkpoint_config(header) == cfg and valid_advance(clock,stop,dt) and
                stop == (float(row["time_s"]), float(row["time_lo_s"])), "Wrong clock")
        require(prev["r"] == fields["r"] and fields["F_3"][0] == 0, "Mesh or wall changed")
        clock = stop
        for j, weight in enumerate(weights, start=1):
            num = 2*i+j
            require(resolved(read(path/f"start-{num}/block.csv")[-1], tol), "Invalid predictor")
            stage, = read(path/f"end-{num}/block.csv")
            require(int(stage["solve"]) == num and int(stage["step"]) == step and
                    float(stage["theta"]) == j/2 and int(stage["negative"]) == int(stage["failures"]) == 0
                    and all(0 <= float(stage[k]) <= tol for k in ("gap", "flux", "energy")),
                    f"Unexpected LW residual or direction for {count} parts, solve {num}")
            largest = max(largest, float(stage["delta"]))
            shells = read(path/f"end-{num}/shells.csv")
            values, changes = [], []
            for k, (r, old, e, f) in enumerate(zip(shells, prev["E_3"], fields["E_3"],
                                                 fields["F_3"][1:], strict=True), 1):
                a, b = float(r["E"]), float(r["trial_E"])
                require(int(r["k"]) == k and min(a,b) > 0, "Invalid stage")
                if j == 2:
                    require(a == e and float(r["F"]) == f, "Endpoint mismatch")
                elif k == len(shells):
                    # Last shell retains the original outer endpoint relation.
                    a, b = (a+old)/2, (b+old)/2
                elif 2*a < old:
                    negative += 1
                values.append(a)
                changes.append(abs(b-a))
            dose += factor*max(values)*weight*dt
            change += factor*max(changes)*weight*dt
        prev = fields
    return ck, dict(parts=count, duration=duration, time_s=stop[0], time_lo_s=stop[1],
                    newton=sum(int(r["newton"]) for r in cost), gmres=sum(int(r["gmres"]) for r in cost),
                    transfers=sum(int(r["h2_transfers"]) for r in cost),
                    matrices=sum(len(read(q)) for q in path.glob("*/block.csv")),
                    T_c=fields["T"][0], rho_c=fields["rho"][0], xH2_c=fields["x_chem_2"][0],
                    h2_defect=defect, extrapolated_negative=negative, peak_fraction=peak,
                    lw_delta=largest, exposure=dose, correction_exposure=change,
                    imbalance_erg=math.fsum(float(r["imbalance"]) for r in read(path/"conservation.csv")))


def audit(seed, root, counts):
    duration = 32*float(read(seed/"solver.csv")[0]["dt_s"])
    results = [evaluate(seed, root/f"tr{count}", count, 133, duration) for count in counts]
    previous, = read(root/"prev1/solver.csv")
    require(int(previous["rejected_newton"]) == 5 and float(previous["dt_s"]) == duration/32,
            "Unexpected unseeded control")
    control = read(seed/"solver.csv")[0]
    require(all(float(previous[k]) == float(control[k]) for k in ("time_s","time_lo_s")),
            "Unseeded control missed native first endpoint")
    ref, target = results[-1]
    for path, record in results:
        require(all(record[k] == target[k] for k in ("duration","time_s","time_lo_s")),
                "Clocks differ")
        for field in compare(ref, path):
            if field["field"] in ("T","rho","x_chem_2","E_3","F_3","h2_pops"):
                record["max_abs_"+field["field"]] = field["max_abs"]
        yield record


if __name__ == "__main__":
    rows = list(audit(Path(sys.argv[1]), Path(sys.argv[2]), map(int, sys.argv[3:])))
    w = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
