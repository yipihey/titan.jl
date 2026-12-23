"""Preserve published @timed measurements from a running Titan worker."""
from pathlib import Path
import argparse
import csv
import fcntl
import hashlib
import math
import time
import tomllib

COUNTERS = ("step_allocated_bytes","step_gc_s","process_peak_rss_bytes")


def sample(root,status):
    if status["state"] not in ("running","step_budget","wall_budget","target"):
        return
    fields = COUNTERS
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


def validate_history(root,stream,source):
    """Require an ordered subset of the same worker ledger, allowing sampling gaps."""
    with (root/"solver.csv").open() as ledger:
        reader = csv.DictReader(ledger)
        accepted = {int(r["step"]):r for r in reader}
        names = list(dict.fromkeys([*reader.fieldnames,*COUNTERS,"provenance"]))
    history = csv.DictReader(stream,strict=True)
    if history.fieldnames!=names:
        raise ValueError("Measurement header differs")
    previous = -1
    for r in history:
        step = int(r["step"])
        if (step<=previous or step not in accepted or r["provenance"]!=source
                or None in r or any(r[k]!=v for k,v in accepted[step].items())
                or any(not 0<=float(r[k])<math.inf for k in COUNTERS)):
            raise ValueError(f"Invalid measurement history at step {step}")
        previous = step
    if previous<0:
        raise ValueError("No prior samples")
    stream.seek(0)
    if not stream.read().endswith("\n"):
        raise ValueError("Incomplete final measurement")
    return previous


def watch(root,out,seconds,append=False):
    if out.resolve().is_relative_to(root.resolve()):
        raise ValueError("Keep measurements outside the run")
    source = hashlib.sha256((root/"provenance.json").read_bytes()).hexdigest()
    if out.is_symlink():
        raise ValueError("Expected a regular file")
    writer = None
    with out.open("r+" if append else "x") as stream:
        fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
        previous = validate_history(root,stream,source) if append else -1
        stream.seek(0,2)
        while True:
            status = tomllib.loads((root/"status.toml").read_text())
            if status["step"]<previous:
                raise ValueError("Worker rolled back behind the measurement history")
            if status["step"]>previous:
                row = sample(root,status)
                if row:
                    row["provenance"] = source
                    if writer is None:
                        writer = csv.DictWriter(stream,fieldnames=row,lineterminator="\n")
                        if not append:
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
    parser.add_argument("--append",action="store_true",
                        help="Validate and extend an existing history after worker restart")
    args = parser.parse_args()
    if not 0<args.seconds<math.inf:
        parser.error("Use a finite positive sampling period")
    watch(**vars(args))
