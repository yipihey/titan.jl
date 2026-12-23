"""Preserve published @timed measurements from a running Titan worker."""
from pathlib import Path
import argparse
import csv
import hashlib
import math
import time
import tomllib


def sample(root,status):
    if status["state"] not in ("running","step_budget","wall_budget","target"):
        return
    fields = ("step_allocated_bytes","step_gc_s","process_peak_rss_bytes")
    if not all(k in status for k in fields):
        return
    step = status["step"]
    with (root/"solver.csv").open() as stream:
        row, = (r for r in csv.DictReader(stream) if int(r["step"])==step)
    for k in ("wall_s","time_s","time_lo_s","dt_s","newton","gmres"):
        if float(row[k])!=status[k]:
            raise ValueError(f"Solver and status disagree at step {step} for {k}")
    if not all(math.isfinite(status[k]) and status[k]>=0 for k in fields):
        raise ValueError("Invalid worker counters")
    return {**row,**{k:status[k] for k in fields}}


def watch(root,out,seconds):
    if out.resolve().is_relative_to(root.resolve()):
        raise ValueError("Keep measurements outside the run")
    source = hashlib.sha256((root/"provenance.json").read_bytes()).hexdigest()
    previous = -1
    writer = None
    with out.open("x") as stream:
        while True:
            status = tomllib.loads((root/"status.toml").read_text())
            if status["step"]>previous:
                row = sample(root,status)
                if row:
                    row["provenance"] = source
                    if writer is None:
                        writer = csv.DictWriter(stream,fieldnames=row,lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    stream.flush()
                    previous = status["step"]
            if status["state"]!="running":
                return
            time.sleep(seconds)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--seconds",type=float,default=3.)
    args = parser.parse_args()
    if not 0<args.seconds<math.inf:
        parser.error("Use a finite positive sampling period")
    watch(**vars(args))
