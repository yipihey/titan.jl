"""Audit shell heat from refine_cloud_step.jl --shells at every temporal resolution.

python3 -B scripts/refinement_heat.py RUN REFINEMENT_DIR > transport.csv
Positive heat enters a shell. Endpoint estimates use the final power of
each accepted substep. The integrated result uses the solver quadrature.
"""
import csv
import math
from pathlib import Path
import struct
import sys

from compare_cloud_forces import snapshot
from compare_cloud_states import read
from refinement_cost import cost


def validate_pass(rows, interval, radii, state):
    """Require shared faces and paired power on the full spherical mesh."""
    tr = end = 0.0
    dt = float(interval["dt_used"])
    changes = []
    for i,radius in enumerate(radii,1):
        row = next(rows,None)
        if row is None or any(row[k] != interval[k] for k in
                              ("step","bins","bin","from_s","time_s","dt_used")):
            raise ValueError("Missing or mismatched shell interval")
        if int(row["shell"]) != i or float(row["outer_cm"]) != radius:
            raise ValueError("Shell index or radius differs")
        if (float(row["initial_rho"]),float(row["initial_T"])) != state[i-1]:
            raise ValueError("Shell history is discontinuous")
        final = (float(row["final_rho"]),float(row["final_T"]))
        if not all(0 < x < math.inf for x in final):
            raise ValueError("Invalid shell endpoint")
        state[i-1] = final
        a,b,c,d,heat = (float(row[key]) for key in
            ("tr_inner_erg_s","tr_outer_erg_s","end_inner_erg_s","end_outer_erg_s","heat_erg"))
        if (a,c)!=(tr,end) or not all(map(math.isfinite,(a,b,c,d,heat))):
            raise ValueError("Inconsistent face power")
        tr,end = b,d
        # Alternative form of the TR-BDF2 weights. Use the gross
        # contributions as scale when the stages nearly cancel. Eight
        # roundings cover the two weights, products and sums.
        w = 1/math.sqrt(2)
        mid,late = dt*w*(a-b),dt*(1-w)*(c-d)
        if abs(heat-(mid+late)) > 8*math.ulp(abs(mid)+abs(late)):
            raise ValueError("Incorrect stage integral")
        changes.append((heat,abs(mid)+abs(late),dt*(c-d)))
    if tr or end:
        raise ValueError("Nonzero exterior convective power")
    return changes


def audit(root,out,*,initial_root=None):
    levels = list(cost(root,out))
    step = levels[0]["step"]
    cfg,_,before = read(root/"ck"/f"ck_{step-1:09d}.h5")
    original = snapshot(root,step,initial_root=initial_root)
    radii = before["r"][1:]
    with (out/"shells.csv").open() as data, (out/"substeps.csv").open() as steps:
        rows, intervals = csv.DictReader(data),csv.DictReader(steps)
        for level in levels:
            n = level["bins"]
            config,t,after = read(out/f"bins-{n}.h5")
            if (config != cfg or t!=original.time or after["r"]!=before["r"] or
                    (n==1 and after!=original.state)):
                raise ValueError("Refined checkpoint differs in configuration, mesh or epoch")
            state = list(zip(before["rho"],before["T"],strict=True))
            changes = [validate_pass(rows,next(intervals),radii,state) for _ in range(level["accepted"])]
            if state != list(zip(after["rho"],after["T"],strict=True)):
                raise ValueError("Shell endpoints disagree with checkpoint")
            for i,series in enumerate(zip(*changes,strict=True)):
                heat,gross,endpoint = map(math.fsum,zip(*series,strict=True))
                if n == 1:
                    # The unrefined endpoint must reproduce the stored specific
                    # heating, including the original Float32 conversion. Both
                    # signs of exact zero have the same physical meaning.
                    rate = endpoint/level["min_dt_s"]/original.mass[i]
                    stored = struct.unpack("<f",struct.pack("<f",rate))[0]
                    if stored != original.frame["cv_heat"][i]:
                        raise ValueError(f"Endpoint heating differs in shell {i+1}")
                yield dict(step=step,bins=n,shell=i+1,outer_cm=radii[i],heat_erg=heat,
                           gross_stage_erg=gross,endpoint_estimate_erg=endpoint,
                           rho=state[i][0],T_K=state[i][1])
        if next(rows,None) is not None:
            raise ValueError("Extra shell rows")


if __name__ == "__main__":
    records = list(audit(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
