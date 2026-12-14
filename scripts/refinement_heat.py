"""Audit shell heat from refine_cloud_step.jl --shells at every temporal resolution.

python3 -B scripts/refinement_heat.py RUN REFINEMENT_DIR > transport.csv
Positive heat enters a shell. Endpoint estimates use the final power of
each accepted substep. The integrated result uses the solver quadrature.
--compare-snapshot measures the difference between the BDF stage and
the saved angular history for transient IR. Verify the snapshot against
its own face fluxes independently. Default requires exact agreement.
"""
import argparse
import csv
import math
from pathlib import Path
import struct
import sys

from compare_cloud_forces import snapshot
from compare_cloud_states import read
from refinement_cost import cost
from cloud_heat import face_power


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


def check_snapshot_flux(frame, radii, mass):
    """Recover each face twice from the adjoining mean luminosities and
    heating, and check against the individually saved outer flux."""
    inner = error = 0.
    n = len(mass)
    for i,(r,m,mean,heat,flux) in enumerate(zip(
            radii,mass,frame["L_conv"],frame["cv_heat"],frame["parcel_flux"],strict=True),1):
        if not (0 < m < math.inf and 0 < r < math.inf and math.isfinite(mean) and math.isfinite(heat)):
            raise ValueError("Invalid snapshot heat or geometry")
        if i == n:  # No exterior parcel. The last flux is stored as missing.
            if not math.isnan(flux):
                raise ValueError("Unexpected exterior flux")
            outer = uncertainty = 0.
        else:
            if not math.isfinite(flux):
                raise ValueError("Missing interior flux")
            area = 4*math.pi*r*r
            outer = area*flux
            # Same Float32 rounding bound as cloud_heat.face_power.
            uncertainty = area*max(abs(flux)*2**-23,2**-149)
        for left,power,bound in ((True,inner,error),(False,outer,uncertainty)):
            value,rounding = face_power(mean,heat,m,inner=left)
            if abs(power-value)>bound+rounding:
                raise ValueError(f"Snapshot power differs in shell {i}")
        inner,error = outer,uncertainty


def audit(root,out,*,initial_root=None,compare_snapshot=False):
    levels = list(cost(root,out))
    step = levels[0]["step"]
    cfg,_,before = read(root/"ck"/f"ck_{step-1:09d}.h5")
    original = snapshot(root,step,initial_root=initial_root)
    radii = before["r"][1:]
    if compare_snapshot:
        if not original.config["radiation"].get("transient_ir"):
            raise ValueError("Separate snapshot check requires transient IR")
        check_snapshot_flux(original.frame,radii,original.mass)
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
                extra = {}
                if compare_snapshot:
                    extra = dict(stage_f32=None,snapshot_f32=None,equal=None)
                if n == 1:
                    rate = endpoint/level["min_dt_s"]/original.mass[i]
                    stored = struct.unpack("<f",struct.pack("<f",rate))[0]
                    published = original.frame["cv_heat"][i]
                    if compare_snapshot:
                        extra.update(stage_f32=stored,snapshot_f32=published,equal=int(stored==published))
                    elif stored != published:
                        raise ValueError(f"Endpoint heating differs in shell {i+1}")
                yield dict(step=step,bins=n,shell=i+1,outer_cm=radii[i],heat_erg=heat,
                           gross_stage_erg=gross,endpoint_estimate_erg=endpoint,
                           rho=state[i][0],T_K=state[i][1],**extra)
        if next(rows,None) is not None:
            raise ValueError("Extra shell rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--compare-snapshot",action="store_true")
    records = list(audit(**vars(parser.parse_args())))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
