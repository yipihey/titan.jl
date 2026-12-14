"""Check --trial step replays before reporting work and wall times.

Run h5diff without tolerances on every checkpoint including warmup. The
timed totals include GC and residual compilation. They describe one pass.
"""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys


def trial(directory):
    with (directory / "cost.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    steps = [int(row["step"]) for row in rows]
    if len(steps) < 2 or steps != list(range(steps[0], steps[-1]+1)):
        raise ValueError(f"Missing or unordered steps in {directory}")
    if [row["warmup"] for row in rows] != ["true"] + ["false"]*(len(rows)-1):
        raise ValueError(f"Expected one warmup step in {directory}")
    return rows


def compare(left, right):
    a, b = trial(left), trial(right)
    for x, y in zip(a, b, strict=True):
        for key in ("step", "dt_s", "newton", "gmres", "transfers", "reuses",
                    "rejected_newton", "rejected_error"):
            if x[key] != y[key]:
                raise ValueError(f"Changed {key} on step {x['step']}")
        name = f"trial-{x['step']}.h5"
        subprocess.run(["h5diff", "-q", left/name, right/name], check=True)
    for label, rows in (("control", a[1:]), ("trial", b[1:])):
        totals = {k: sum(int(r[k]) for r in rows)
                  for k in ("gmres", "dual_calls", "allocated_bytes")}
        timings = {k: math.fsum(float(r[k]) for r in rows)
                   for k in ("wall_s", "gc_s", "compile_s")}
        if not all(math.isfinite(v) and v >= 0 for v in timings.values()) or not timings["wall_s"]:
            raise ValueError("Invalid timing")
        yield dict(label=label, matched=len(rows)+1, first_timed=rows[0]["step"],
                   last_timed=rows[-1]["step"], **totals, **timings,
                   peak_rss_bytes=max(int(r["peak_rss_bytes"]) for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("trial", type=Path)
    args = parser.parse_args()
    results = list(compare(args.control, args.trial))
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
