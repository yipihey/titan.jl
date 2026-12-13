"""Audit the radiation pressure contribution to outward boundary work.

Usage: cloud_boundary_work.py VERIFIED_PREFIX EXACT_REPLAY [EXACT_REPLAY ...]
Each replay directory contains work.csv from replay_cloud_radiation.jl.
Report only the pressure change in the ledger, holding the solution fixed.
Use --ledger to compare one replay's corrected conservation.csv with
the prediction from the individual groups and the archived budget.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
from itertools import groupby


def records(path):
    with path.open() as source:
        yield from csv.DictReader(source)


def stage_precision(rows):
    """Compare the two actual Float64 pressure sums before near cancellation."""
    changes,spacings = [],[]
    for _,stage in groupby(rows,lambda r:r["point"]):
        group = list(stage)
        first = group[0]
        factor = float(first["weight"])*float(first["dt_s"])
        area_speed = float(first["Au"])
        energy = power = 0.
        for r in group:
            if any(r[k]!=first[k] for k in ("weight","dt_s","Au")):
                raise ValueError("Inconsistent stage geometry or duration")
            # Explicit left folds match Julia. Python sum can compensate.
            energy += float(r["E"])
            power += float(r["stage_erg_s"])
        legacy = area_speed*(energy/3.)
        changes.append(factor*(power-legacy))
        spacings.append(abs(factor)*math.ulp(power))
    return dict(stage_change_erg=math.fsum(changes),pressure_spacing_erg=math.fsum(spacings))


def audit(prefix, directories, *, ledger=False):
    accepted = list(records(prefix/"solver.csv"))
    energies = list(records(prefix/"conservation.csv"))
    # Verified continuation ledgers start at the first new solve. Keep
    # absolute step numbers on both sides of the restart.
    start = int(accepted[0]["step"])
    previous = start-1
    if start<1 or any(int(a["step"])!=i or int(e["step"])!=i
                      for i,(a,e) in enumerate(zip(accepted,energies,strict=True),start)):
        raise ValueError("Missing or mismatched accepted step")
    for directory in directories:
        for step,rows in groupby(records(directory/"work.csv"),lambda row:int(row["step"])):
            if not previous<step<start+len(accepted):
                raise ValueError("Expected increasing steps from this run")
            previous = step
            state,budget = accepted[step-start],energies[step-start]
            if state["mode"]!="trbdf2":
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
                       adjusted_erg=base+delta,delta_over_escaped=delta/escape if escape else None,
                       **(stage_precision(rows) if ledger else {}))


def compare_budget(old,new,projection):
    if int(old["step"])!=projection["step"] or int(new["step"])!=projection["step"]:
        raise ValueError("Unmatched replay step")
    for key in ("dE_tot","src_net","h2_escaped_erg","h2_held_erg"):
        if float(old[key])!=float(new[key]):
            raise ValueError("Changed "+key)
    for row in (old,new):
        if not all(math.isfinite(float(v)) for v in row.values()):
            raise ValueError("Nonfinite energy budget")
        if float(row["dE_tot"])+float(row["flux_work"])-float(row["src_net"])!=float(row["imbalance"]):
            raise ValueError("Inconsistent imbalance")
    before,after = float(old["flux_work"]),float(new["flux_work"])
    # The diagnostic adds pressure inside each stage. The independent
    # projection integrates only the differences in group pressure.
    gap = math.fsum([after,-before,-projection["delta_all_erg"]])
    stage_gap = math.fsum([after,-before,-projection["stage_change_erg"]])
    return dict(**projection,reported_erg=float(new["imbalance"]),
                work_change_erg=after-before,work_gap_erg=gap,
                gap_in_flux_ulps=gap/math.ulp(before),stage_gap_in_flux_ulps=stage_gap/math.ulp(before))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix",type=Path)
    parser.add_argument("replays",nargs="+",type=Path)
    parser.add_argument("--ledger",action="store_true")
    args = parser.parse_args()
    rows = list(audit(args.prefix,args.replays,ledger=args.ledger))
    if not rows or (args.ledger and len(args.replays)!=1):
        parser.error("Need replay rows and exactly one replay in ledger mode")
    if args.ledger:
        old = {int(r["step"]):r for r in records(args.prefix/"conservation.csv")}
        corrected = records(args.replays[0]/"conservation.csv")
        rows = [compare_budget(old[p["step"]],r,p) for r,p in zip(corrected,rows,strict=True)]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
