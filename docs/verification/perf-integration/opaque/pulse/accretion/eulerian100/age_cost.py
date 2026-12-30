"""Whole-step cost between first crossings of local accretion ages."""
import csv
import sys
from pathlib import Path

from collapse import track
from compare import history, summarize
from contraction import timed

YEAR = 31557600


def costs(root, nz, continuation):
    # Link the accepted-step costs to the same parent and age as contraction.py.
    logs = {}
    selected = []
    for age, sample in timed(track(root, nz, continuation), nz):
        step, _, _, _, mass, path = sample
        if path not in logs:
            logs[path] = {r["step"]: r for r in history(path, 681 if nz == 209 and path == root else None)}
        row = logs[path][step]
        if row["mass"] != mass or min(row["wall"], row["dt"]) <= 0:
            raise ValueError(f"inconsistent timing record at {step}")
        selected.append((age / YEAR, row))
        if age >= 6 * YEAR:
            break
    else:
        raise ValueError("missing six-year crossing")
    for lo, hi in [(.1, 1), (1, 6), (.1, 6)]:
        i, j = [next(k for k, (t, _) in enumerate(selected) if t >= bound) for bound in (lo, hi)]
        start, a = selected[i]
        end, b = selected[j]
        window = [r for _, r in selected[i+1:j+1]]
        if not window or abs(sum(r["dt"] for r in window) / YEAR - (end-start)) > 1e-10:
            raise ValueError("unresolved or inconsistent age interval")
        yield [nz, lo, hi, start, end, *summarize(window, a["mass"], b["mass"])]


if __name__ == "__main__":
    coarse, parent, run = map(Path, sys.argv[1:])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("nz low_yr high_yr start_yr end_yr first last count start_Msun end_Msun end_T_K years mean_dt_s median_dt_s mean_wall_s median_wall_s total_wall_s sim_s_per_wall_s mean_iters rejects".split())
    for root, nz in [(coarse, 100), (parent, 209)]:
        for row in costs(root, nz, run):
            writer.writerow([f"{x:.9g}" for x in row])
