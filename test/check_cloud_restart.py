"""Check a retained-workspace comparison against the original solver and H2 ledgers.

python3 -B test/check_cloud_restart.py VERIFIED_PREFIX RESTART_CSV STEP
"""
import csv
from pathlib import Path
import sys


def verify(root, replay, boundary):
    def read(path):
        with path.open() as f:
            yield from csv.DictReader(f)

    def by_step(name):
        return {int(row["step"]):row for row in read(root / name)}

    solver, energy = by_step("solver.csv"), by_step("conservation.csv")
    labels = ("approach", "retained", "fresh")
    for label,row in zip(labels,read(replay),strict=True):
        step = boundary if label == "approach" else boundary+1
        if (row["label"] != label or int(row["step"]) != step or row["exact"] != "true"
                or float(row["max_abs_E"]) != 0 or float(row["max_abs_F"]) != 0):
            raise ValueError(f"Different state at {label}")
        original = solver[step]
        if original["mode"] != "trbdf2" or any(
                row[k] != original[k] for k in ("time_s","dt_s","newton","gmres")):
            raise ValueError(f"Time or nonlinear work differs at {label}")
        if row.get("time_lo_s") != original.get("time_lo_s"):
            raise ValueError(f"Low time component differs at {label}")
        # Starting cold can replace a cache hit with another transfer.
        calls = sum(int(row[k]) for k in ("transfers","reuses"))
        if calls != int(original["h2_transfers"])+int(original["h2_reuses"]):
            raise ValueError(f"Different transfer call count at {label}")
        if any(row[k] != energy[step]["h2_"+k] for k in ("held_erg","escaped_erg")):
            raise ValueError(f"Different H2 energy at {label}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
