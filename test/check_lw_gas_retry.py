"""Audit a single retry with failed gas corrections and uncorrected successes."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

from check_native_cloud_lw import summarize
from check_thermal_retry import measure, read, require, single_retry


def failures(rows, call, nz, tol):
    """Check all rejected shells, including trials with no candidate field."""
    require(len(rows) in (nz, 2*nz), "Partial trial")
    raw = measure(rows[:nz], call, nz, tol, "before")
    tested = len(rows) > nz
    peak = measure(rows[nz:], call, nz, tol, "after") if tested else raw
    require(raw["failures"] and peak["failures"], "Unexpected successful trial")
    failed = [r for r in rows[-nz:] if r["closed"] == "false"]
    separate = 0
    without_lw = combined_error = 0.
    for r in failed:
        gas = float(r["gas"])
        group = [float(r[f"row{g}"]) for g in range(1, 7)]
        require(all(map(math.isfinite, group)), "Invalid group residual")
        scale = float(r["dt"])/float(r["acoustic"])/tol
        if r["combined"] == "true":
            gas_without_lw = gas + group[2]
        else:
            separate += 1
            gas_without_lw = gas
        without_lw = max(without_lw, abs(gas_without_lw)*scale)
        combined_error = max(combined_error, abs(math.fsum([gas, *group]))*scale)
    return dict(tested=tested, before=raw["ratio"], **peak, separate=separate,
                without_lw=without_lw, combined_error=combined_error)


def audit(original, trial):
    event, cfg, status, calls, limit, split = single_retry(original, trial)
    tol = cfg["newton_tol"]
    errors = read(trial/"errors.csv")
    updates = read(trial/"corrections.csv")
    require(all(r["step"] == event["step"] for r in errors+updates), "Mixed step")
    summary = summarize(errors, updates, float(event["dt_s"]), tol)
    require(summary["error"] == float(event["error_estimate"]), "Changed controller error")
    # This trace records a gas profile only when the raw check failed.
    # Missing calls are successes only if counters and line requests agree.
    gates = {}
    for i, group in groupby(read(trial/"gates.csv"), lambda r: int(r["call"])):
        require(max(gates, default=0) < i <= len(calls), "Unordered trial")
        gates[i] = failures(list(group), calls[i-1], status["nz"], tol)
    require(status["thermal_accepted_this_process"] == 0 and
            len(gates) == status["thermal_trials_this_process"] and
            all(i in gates for i in range(1, limit+1)) and
            split not in gates and len(calls) not in gates and
            int(event["h2_transfers"])+int(event["h2_reuses"]) == 3+len(calls)-len(gates),
            "Gas checks do not explain the stage decisions")
    for i, call in enumerate(calls, 1):
        stage = "rejected_TR" if i <= limit else "TR" if i <= split else "BDF"
        yield dict(call=i, stage=stage, linear=call["linear_work"], lw_peak=call["lw_work"],
                   lw_only=call["lw_only"], lw_residual_only=call["lw_residual_only"],
                   raw_failed=i in gates, **gates.get(i, {}))


if __name__ == "__main__":
    rows = list(audit(*map(Path, sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
