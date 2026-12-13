"""Audit accepted, energetically unbalanced steps with unchanged physical fields.

Use on a cloud_prefix.py verified run. Zero estimated error or equilibrium
alone does not establish stagnation. This diagnoses a particular failure
mode without classifying slowly changing solutions.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import subprocess
import sys

from cloud_prefix import history


def same_state(root, i):
    def ck(n):
        return root / "ck" / f"ck_{n:09d}.h5"
    diff = subprocess.run(["h5diff", "-q", ck(i-1), ck(i), "/state", "/state"])
    if diff.returncode not in (0, 1):
        diff.check_returncode()
    return diff.returncode == 0


def intervals(root, stop, equal=same_state):
    if stop < 1:
        raise ValueError("expected at least one step")
    def records(name):
        return history(root / name, ((i, None) for i in range(1, stop+1)))[1]
    solver, energy = records("solver.csv"), records("conservation.csv")

    def stalled(i):
        row = energy[i-1]
        change, imbalance = map(float, (row["dE_tot"], row["imbalance"]))
        if not math.isfinite(change) or not math.isfinite(imbalance):
            raise ValueError(f"nonfinite energy ledger at {i}")
        # An unchanged state must have unchanged total energy. The converse
        # fails for equilibria and conservative redistribution.
        return change == 0 and imbalance != 0 and equal(root, i)

    for flag, indices in groupby(range(1, stop+1), key=stalled):
        if not flag:
            continue
        steps = list(indices)
        first, last = steps[0], steps[-1]
        rows = solver[first-1:last]
        ledger = energy[first-1:last]
        yield dict(first=first, last=last, accepted=len(rows),
                   sum_dt_s=math.fsum(float(r["dt_s"]) for r in rows),
                   max_error=max(float(r["error_estimate"]) for r in rows),
                   imbalance_erg=math.fsum(float(r["imbalance"]) for r in ledger),
                   h2_escaped_erg=math.fsum(float(r["h2_escaped_erg"]) for r in ledger))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("stop", type=int)
    args = parser.parse_args()
    for n, row in enumerate(intervals(args.run, args.stop)):
        if not n:
            out = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            out.writeheader()
        out.writerow(row)
