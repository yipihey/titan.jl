"""Compare central IR luminosity and instantaneous net production.

Use a medium from cloud_ir_medium.jl and the same pinned checkpoints.
The stationary, transparent limit predicts F(r)=q*r/3 for uniform
production q. A moving, time-dependent solution can violate this limit.
This diagnostic does not replace the stage-integrated energy ledger.
"""
import argparse
import csv
from itertools import islice
import math
from pathlib import Path
import sys

from cloud_prefix import pinned_provenance
from compare_cloud_states import read

C_LIGHT = 2.99792458e10  # cm/s


def measure(row, state, boost):
    r, B = row["r"], row["B"]
    if not (r > 0 and B > 0 and state["r"][0] == state["u"][0] == state["F_1"][0] == 0):
        raise ValueError("Expected a regular centre and positive incident bath")
    q = C_LIGHT * (row["continuum"] + row["group_lines"] - row["absorb"] * row["evolved"])
    q_hd = C_LIGHT * (row["hd_emit"] - row["hd_absorb"] * row["evolved"])
    # Remove only the incoming bath's comoving dipole. Do not transform
    # the excess or assume that the group contains an entire blackbody.
    flux = state["F_1"][1] + boost * row["v"]
    div = 3 * flux / r
    return dict(step=int(row["step"]), time_s=row["time_s"], time_lo_s=row["time_lo_s"],
                r_cm=r, source=q, hd_source=q_hd, corrected_flux=flux,
                divergence=div, div_over_source=div/q if q else None,
                storage_per_bath_s=(q-div)/B,
                excess1=(row["evolved"]-B)/B, excess2=(state["E_1"][1]-B)/B,
                temp_jump_K=state["T"][0]-state["T"][1], hd1=state["x_chem_6"][0])


def balance(root, prefix, medium, last):
    if last < 1:
        raise ValueError("Need at least one accepted step")
    pinned_provenance(root,prefix,range(last+1))

    def load(k):
        return read(root/"ck"/f"ck_{k:09d}.h5",precise=True)

    cfg, clock, initial = load(0)
    if clock != (0.,0.) or initial["u"][1] == 0:
        raise ValueError("Expected a moving first face in the initial cloud")
    # cloud_ir_medium.jl verifies the initial F=-boost*u on every face.
    boost = -initial["F_1"][1]/initial["u"][1]
    B = initial["E_1"][0]
    n = len(initial["T"])
    with medium.open() as stream:
        records = csv.DictReader(stream)
        for step in range(1,last+1):
            config, clock, s = load(step)
            if config != cfg or s["r"] != initial["r"]:
                raise ValueError("Changed grid or configuration")
            rows = [{k:float(v) for k,v in rec.items()} for rec in islice(records,n)]
            for i,row in zip(range(n),rows,strict=True):
                if (not all(map(math.isfinite,row.values())) or
                    (row["step"],row["shell"],row["time_s"],row["time_lo_s"],row["B"],
                     row["r"],row["v"],row["evolved"]) !=
                    (step,i+1,*clock,B,s["r"][i+1],s["u"][i+1],s["E_1"][i])):
                    raise ValueError("Medium and checkpoint differ")
            yield measure(rows[0],s,boost)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("prefix",type=Path)
    parser.add_argument("medium",type=Path)
    parser.add_argument("last",type=int)
    args = parser.parse_args()
    for i,entry in enumerate(balance(args.run,args.prefix,args.medium,args.last)):
        if i==0:
            writer = csv.DictWriter(sys.stdout, fieldnames=entry, lineterminator="\n")
            writer.writeheader()
        writer.writerow(entry)
