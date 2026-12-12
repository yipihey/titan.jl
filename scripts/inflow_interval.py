"""Reduce a complete inflow_audit.jl replay with h2_interval.jl endpoint sums.

Usage: python3 scripts/inflow_interval.py replay.csv HISTORY_DIR > budget.csv
HISTORY_DIR must contain conservation.csv, solver.csv and increments.csv.
"""
import csv
from math import fsum, isfinite
from pathlib import Path
import sys


def read(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def interval(replay, history):
    steps = read(replay)
    energy = read(history / "conservation.csv")
    solver = read(history / "solver.csv")
    changes = read(history / "increments.csv")
    if not steps or not len(steps) == len(energy) == len(solver) == len(changes):
        raise ValueError("Empty or incomplete interval")
    run = steps[0]["run"]
    for i, (a, b, c, d) in enumerate(zip(steps, energy, solver, changes), 1):
        if any(int(row["step"]) != i for row in (a, b, c, d)):
            raise ValueError(f"Missing or unordered step {i}")
        if not (a["run"] == d["run"] == run
                and float(a["t_s"]) == float(c["time_s"])
                and float(a["dt_s"]) == float(c["dt_s"])
                and float(a["escaped_erg"]) == float(b["h2_escaped_erg"])
                and float(a["old_erg"]) == float(b["imbalance"])):
            raise ValueError(f"Mismatched replay at step {i}")
    scale = fsum(abs(float(a["escaped_erg"])) for a in steps)
    if not isfinite(scale) or scale <= 0:
        raise ValueError("Expected a finite, nonzero H₂ energy scale")
    for name in ("old", "revised"):
        raw = [float(a[name + "_erg"]) for a in steps]
        # The ledger records ΔE_stored - ΔE_high_precision as rounding.
        corrected = [x - float(d["dE_rounding_erg"]) for x, d in zip(raw, changes)]
        if not all(map(isfinite, corrected)):
            raise ValueError("Invalid energy difference")
        yield dict(run=run, steps=len(steps), t_s=steps[-1]["t_s"], ledger=name,
                   abs_escape_erg=scale, reported_erg=fsum(raw),
                   reduced_erg=fsum(corrected), relative=fsum(corrected)/scale,
                   relative_L1=fsum(map(abs, corrected))/scale)


if __name__ == "__main__":
    summaries = list(interval(*map(Path, sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout, fieldnames=summaries[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(summaries)
