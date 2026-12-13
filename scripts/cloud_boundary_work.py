"""Audit the radiation pressure contribution to outward boundary work.

Usage: cloud_boundary_work.py VERIFIED_PREFIX EXACT_REPLAY [EXACT_REPLAY ...]
Each replay directory contains work.csv from replay_cloud_radiation.jl.
Report only the pressure change in the ledger, holding the solution fixed.
"""
import csv
import math
from pathlib import Path
import sys
from itertools import groupby


def records(path):
    with path.open() as source:
        yield from csv.DictReader(source)


def audit(prefix, directories):
    accepted = list(records(prefix/"solver.csv"))
    energies = list(records(prefix/"conservation.csv"))
    previous = 0
    for directory in directories:
        for step,rows in groupby(records(directory/"work.csv"),lambda row:int(row["step"])):
            if not previous<step<=len(accepted):
                raise ValueError("Expected increasing steps from this run")
            previous = step
            state,budget = accepted[step-1],energies[step-1]
            if (int(state["step"])!=step or int(budget["step"])!=step or
                    state["mode"]!="trbdf2"):
                raise ValueError("Missing accepted TR-BDF2 step")
            rows = list(rows)
            expected = [(p,g) for p in ("midpoint","endpoint") for g in range(1,7)]
            if [(r["point"],int(r["group"])) for r in rows]!=expected:
                raise ValueError("Expected both stages and all six groups")
            for row in rows:
                if any(float(state[k])!=float(row[k]) for k in ("time_s","time_lo_s","dt_s")):
                    raise ValueError("Mismatched step clocks")
                if not all(math.isfinite(float(v)) for k,v in row.items() if k!="point"):
                    raise ValueError("Nonfinite work data")
                if float(row["delta_erg"])!=float(row["weight"])*float(row["dt_s"])*float(row["delta_erg_s"]):
                    raise ValueError("Inconsistent integrated work")
            delta = math.fsum(float(r["delta_erg"]) for r in rows)
            ir = math.fsum(float(r["delta_erg"]) for r in rows if int(r["group"])==1)
            base = float(budget["imbalance"])
            escape = float(budget["h2_escaped_erg"])
            yield dict(step=step,time_s=state["time_s"],time_lo_s=state["time_lo_s"],
                       imbalance_erg=base,delta_IR_erg=ir,delta_all_erg=delta,
                       adjusted_erg=base+delta,delta_over_escaped=delta/escape if escape else None)


if __name__=="__main__":
    if len(sys.argv)<3:
        raise SystemExit(__doc__)
    rows = list(audit(Path(sys.argv[1]),map(Path,sys.argv[2:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
