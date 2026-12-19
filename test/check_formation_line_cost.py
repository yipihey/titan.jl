"""Compare equal proposals for cost and equal endpoints for state changes."""
from itertools import groupby
from pathlib import Path
import sys
import tomllib

from check_formation_retries import check_retry, stages as control_stages
from check_precision_retry import audit, check_samples
from cloud_prefix import clock_after
from cloud_spectrum import check, checkpoint
from compare_cloud_states import checkpoint_config, compare, read
from compare_projection_window import records, save


def verify(root, folder, step, cap):
    row, = records(folder/"sequence.csv")
    old, begin, initial = read(checkpoint(root, step-1), precise=True)
    cfg, end, state = read(folder/f"trial-{step}.h5", precise=True)
    expected = checkpoint_config(old)
    solver = expected["solver"]
    check("compensated_atomic_lines" not in solver and solver["h2_iteration"] == "secant",
          "Unexpected control")
    solver["compensated_atomic_lines"] = True
    check(checkpoint_config(cfg) == expected and initial["r"] == state["r"], "Changed inputs")
    dt = float(row["dt_s"])
    check(int(row["step"]) == step and float(row["cap_s"]) == cap
          and clock_after(begin, dt) == end == (float(row["time_s"]), float(row["time_lo_s"])),
          "Changed trial clock")
    blocks = [list(g) for _, g in groupby(records(folder/"peaks.csv"), lambda r: r["dt"])]
    check(len(blocks) == 1+int(row["rejected_error"]) and row["rejected_newton"] == "0"
          and float(blocks[0][0]["dt"]) == cap and float(blocks[-1][0]["dt"]) == dt,
          "Unexpected retry or changed first proposal")
    families = {"T", "rho", "u", "w", "x", "y", "E"} | {f"E{i}" for i in range(1, 7)}
    for i, group in enumerate(blocks):
        final = i == len(blocks)-1
        values = {r["family"]: r for r in group}
        score = max(float(r["value"]) for r in group)
        check(len(group) == len(values) and values.keys() == families and (score <= 1.2) == final
              and all(int(r["step"]) == step and float(r["emax"]) == score and float(r["limit"]) == 1.2
                      and float(r["rtol"]) == solver["dterr_rtol"] for r in group),
              "Changed error decision")
        check_samples(values, solver["dterr_rtol"], initial, state if final else None)
        if not final:
            check_retry(float(group[0]["dt"]), score, float(blocks[i+1][0]["dt"]))
    check(row["err_est"] == blocks[-1][0]["emax"], "Wrong accepted score")
    stages = list(records(folder/"stages.csv"))
    check([r["stage"] for r in stages] == ["midpoint", "endpoint"]
          and sum(int(r["newton"]) for r in stages) == int(row["accepted_newton"])
          and sum(int(r["gmres"]) for r in stages) <= int(row["gmres"])
          and 0 <= int(row["thermal_accepted"]) <= int(row["thermal_trials"])
          and all(0 < int(r["solves"]) <= solver["newton_max_iter"]
                  and all(0 <= float(r[k]) <= solver["h2_coupling_tol"] for k in ("thermal", "relative"))
                  for r in stages), "Wrong accepted stage work or H₂ closure")
    return row, max(blocks[0], key=lambda r: float(r["value"])), stages


def analyze(root, traces, candidate, out):
    costs, physics, gaps = [], [], []
    settings = tomllib.loads((root/"config.toml").read_text())["solver"]
    for step in (1762, 1763, 1770, 1771):
        baseline = traces/f"step{step}"
        run = candidate/f"step{step}"
        audit(root, baseline/"peaks.csv")
        control, = records(baseline/"sequence.csv")
        original = list(control_stages(root/"pin", baseline, step, settings))
        free, first, stages = verify(root, run/"free", step, float(control["proposal_s"]))
        check(free["proposal_s"] == control["proposal_s"], "Changed starting proposal")
        costs.append(dict(step=step, proposal_s=control["proposal_s"], control_s=control["dt_s"],
                          free_s=free["dt_s"], first_field=first["family"], index=first["k"],
                          component=first["component"], first_score=first["value"],
                          free_retries=free["rejected_error"], control_gmres=control["gmres"],
                          free_gmres=free["gmres"],
                          control_rejected_gmres=sum(r["gmres"] for r in original if not r["accepted"]),
                          free_rejected_gmres=int(free["gmres"])-sum(int(r["gmres"]) for r in stages),
                          control_accepted_newton=control["accepted_newton"],
                          free_accepted_newton=free["accepted_newton"],
                          control_accepted_gas=sum(r["solves"] for r in original if r["accepted"]),
                          free_accepted_gas=sum(int(r["solves"]) for r in stages),
                          control_requests=int(control["transfers"])+int(control["reuses"]),
                          free_requests=int(free["transfers"])+int(free["reuses"]),
                          corrections=free["thermal_accepted"], attempts=free["thermal_trials"]))
        # Replaying at a fixed cap can remove a retry. Never report that
        # cost as the cost of the freely selected step.
        mode = "free" if control["dt_s"] == free["dt_s"] else "paired"
        paired = free if mode == "free" else verify(root, run/mode, step, float(control["dt_s"]))[0]
        check(all(paired[k] == control[k] for k in ("time_s", "time_lo_s", "dt_s")), "Unpaired clocks")
        delta = list(compare(checkpoint(root, step), run/mode/f"trial-{step}.h5", compensated_atomic_lines=True))
        gaps.extend(dict(step=step, **r) for r in delta)
        original_budget, = (r for r in records(root/"pin/radiation_budget.csv") if int(r["step"]) == step)
        ledger, = (r for r in records(root/"pin/conservation.csv") if int(r["step"]) == step)
        check(all(ledger[k] == control[k] for k in ("dE_tot", "flux_work", "src_net", "imbalance"))
              and ledger["h2_escaped_erg"] == control["escaped_erg"], "Wrong control energy")
        budgets = []
        for folder in (baseline, run/mode):
            r, = records(folder/"radiation.csv")
            check(int(r["step"]) == step and r["dt_s"] == control["dt_s"], "Wrong radiation interval")
            budgets.append(r)
        check(budgets[0] == original_budget, "Wrong reference radiation residuals")
        physics.append(dict(step=step, paired=mode, dt_s=control["dt_s"],
                            control_gross_erg=budgets[0]["absolute_erg"], trial_gross_erg=budgets[1]["absolute_erg"],
                            control_peak=budgets[0]["relative"], trial_peak=budgets[1]["relative"],
                            control_imbalance_erg=control["imbalance"], trial_imbalance_erg=paired["imbalance"],
                            control_escaped_erg=control["escaped_erg"], trial_escaped_erg=paired["escaped_erg"]))
    out.mkdir()
    for name, rows in (("cost", costs), ("physics", physics), ("changes", gaps)):
        save(out/(name+".csv"), rows)


if __name__ == "__main__":
    analyze(*map(Path, sys.argv[1:]))
