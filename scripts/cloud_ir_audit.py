"""Compare prescribed-medium time-dependent IR sweeps at identical endpoints.

python3 -B scripts/cloud_ir_audit.py REPLAYS VERIFIED_PREFIX [--red]
For red, substitute only IR stress in the saved buoyancy calculation.
"""
import argparse
import csv
import math
import hashlib
from pathlib import Path
import sys

from red_stress import gradient

HERE = Path(__file__).resolve().parents[1]/"docs/verification/red/density/settling"


def data(path):
    with path.open() as f:
        for record in csv.DictReader(f):
            yield {k:float(v) for k,v in record.items()}


def buoyancy(row,face,inner,outer):
    if not (face["zone"]==2 and inner["zone"]==2 and outer["zone"]==3 and
            row["evolved2"]==inner["evolved"] and
            all(r["step"]==row["step"] and r["time_s"]==row["time"]
                for r in (face,inner,outer))):
        raise ValueError("Different face or time")
    # Replace only one group. Preserve the exact original gas pressure,
    # Γ₁, density and all other radiation stresses in this sensitivity.
    def replace(key,k,s):
        return math.fsum([face[key],-s["stress"],row["bath"]/3,row[f"pressure{k}"]])
    trial = dict(face,ambient_inner=replace("ambient_inner",2,inner),
                 ambient_outer=replace("ambient_outer",3,outer))
    return dict(original_drive=gradient(face)["drive"],trial_drive=gradient(trial)["drive"],
                original_jump=outer["stress"]-inner["stress"],
                trial_jump=row["pressure3"]-row["pressure2"])


def audit(root,prefix,red):
    digest = hashlib.sha256((prefix/"prefix.sha256").read_bytes()).hexdigest()
    files = ("base","spatial","temporal","both","fixed","hd")
    if red:
        faces = [r for r in data(HERE/"faces.csv") if r["zone"]==2]
        groups = [r for r in data(HERE/"ir.csv") if r["angles"]==256]
        if len(groups)!=3*len(faces):
            raise ValueError("Missing original IR profiles")
    with (prefix/"solver.csv").open() as f:
        ledger = csv.DictReader(f)
        variants = [data(root/(name+".csv")) for name in files]
        for step,(clock,*tables) in enumerate(zip(ledger,*variants,strict=True),1):
            a,space,time,both,fixed,hd = tables
            if int(clock["step"])!=step or not all(
                    r["step"]==step and r["time"]==float(clock["time_s"]) and
                    r["time_lo_s"]==float(clock["time_lo_s"]) and
                    r["dt"]==float(clock["dt_s"]) and r["bath"]==a["bath"] and
                    r["evolved2"]==a["evolved2"] and (r["split"],r["substeps"])==mesh and
                    all(map(math.isfinite,r.values()))
                    for r,mesh in zip(tables,[(1,1),(2,1),(1,2),(2,2),(1,1),(1,1)],strict=True)):
                raise ValueError("Mismatched IR replay")
            def delta(r):
                return (r["excess2"]-a["excess2"])/a["bath"]
            result = dict(prefix_sha256=digest,step=step,time_s=a["time"],dt_s=a["dt"],time_lo_s=clock["time_lo_s"],
                          evolved_over_replay=a["evolved2"]/(a["bath"]+a["excess2"]),
                          excess_over_bath=a["excess2"]/a["bath"],
                          spatial_delta=delta(space),temporal_delta=delta(time),
                          both_delta=delta(both),fixed_delta=delta(fixed),
                          hd_over_bath=hd["excess2"]/a["bath"])
            # Subtract the bath before normalization. Recovering an excess
            # from the rounded total ratio loses the smallest signals.
            excess = a["evolved2"]-a["bath"]
            result["solver_excess"] = excess/a["bath"]
            result["excess_gap"] = (excess-a["excess2"])/a["bath"]
            if red:
                result.update(dict.fromkeys(("original_drive","trial_drive","original_jump","trial_jump")))
                if step<=len(faces):
                    result.update(buoyancy(a,faces[step-1],*groups[3*step-2:3*step]))
            yield result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("prefix",type=Path)
    parser.add_argument("--red",action="store_true")
    rows = list(audit(**vars(parser.parse_args())))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
