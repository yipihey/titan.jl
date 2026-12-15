"""Check --trial step replays before reporting work and wall times.

Run h5diff without tolerances on every checkpoint including warmup. The
timed totals include GC and residual compilation. They describe one pass.
For a profiled control, specify --archive RUN PIN to use its original
checkpoints. Sampling overhead is then present only in the control.
"""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys
from cloud_prefix import history, pinned_provenance


def trial(directory):
    with (directory / "cost.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    steps = [int(row["step"]) for row in rows]
    if len(steps) < 2 or steps != list(range(steps[0], steps[-1]+1)):
        raise ValueError(f"Missing or unordered steps in {directory}")
    if [row["warmup"] for row in rows] != ["true"] + ["false"]*(len(rows)-1):
        raise ValueError(f"Expected one warmup step in {directory}")
    return rows


def compare(left, right, archive=None):
    a, b = trial(left), trial(right)
    if archive:
        root,pin = archive
        start,stop = int(a[0]["step"]),int(a[-1]["step"])
        pinned_provenance(root,pin,range(start-1,stop+1))
        _,ledger = history(root/"solver.csv",((k,None) for k in range(1,stop+1)))
        for row in a:
            recorded = ledger[int(row["step"])-1]
            for key in ("dt_s","newton","gmres","rejected_newton","rejected_error"):
                if float(row[key])!=float(recorded[key]):
                    raise ValueError(f"Control disagrees with ledger on {key} at {row['step']}")
            # A cold start cannot reuse a transfer from the previous endpoint.
            if row["warmup"]=="false":
                for key in ("transfers","reuses"):
                    if row[key]!=recorded["h2_"+key]:
                        raise ValueError(f"Control disagrees with line ledger at {row['step']}")
    for x, y in zip(a, b, strict=True):
        for key in ("step", "dt_s", "newton", "gmres", "transfers", "reuses",
                    "rejected_newton", "rejected_error"):
            if x[key] != y[key]:
                raise ValueError(f"Changed {key} on step {x['step']}")
        name = f"trial-{x['step']}.h5"
        control = root/"ck"/f"ck_{int(x['step']):09d}.h5" if archive else left/name
        subprocess.run(["h5diff", "-q", control, right/name], check=True)
    for label, rows in (("control", a[1:]), ("trial", b[1:])):
        profiled = archive and label=="control" and "dual_calls" not in rows[0]
        totals = {k: None if profiled and k=="dual_calls" else sum(int(r[k]) for r in rows)
                  for k in ("gmres","dual_calls","allocated_bytes")}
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
    parser.add_argument("--archive", type=Path, nargs=2, metavar=("RUN","PIN"))
    args = parser.parse_args()
    results = list(compare(args.control, args.trial, args.archive))
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
