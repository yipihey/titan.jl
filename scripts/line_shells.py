"""Resolve the strongest systemic H₂ diameter line into signed radial cells.

python3 -B scripts/line_shells.py TABLES RUN PIN DEPTH_HISTORY STEP [STEP ...]
Use check_line_depths.py --explorer for DEPTH_HISTORY. The outward
column starts at each shell's outer edge. All depths are at the rest
frequency of the observer at the centre, with both velocity signs allowed.
"""
import csv
import math
from pathlib import Path
import sys

from check_line_depths import coefficients, transitions
from cloud_prefix import file_digest, pinned_provenance
from compare_cloud_states import read


def shell_depths(tables,run,pin,history,steps):
    pinned_provenance(run,pin,steps)
    digest=file_digest(pin)
    model=list(transitions(tables))
    with history.open() as stream:
        rows=list(csv.DictReader(stream))
    for k in steps:
        if not 0<=k<len(rows):
            raise ValueError("Step outside depth history")
        row=rows[k]
        line=int(row["line"])
        _,clock,s=read(run/"ck"/f"ck_{k:09d}.h5",precise=True)
        if (int(row["step"])!=k or row["prefix_sha256"]!=digest or not 1<=line<=len(model)
                or clock!=(float(row["time_s"]),float(row["time_lo_s"]))):
            raise ValueError("Unmatched optical depth sample")
        u,l,A,wave,g,quantum=model[line-1]
        if tuple(int(row[name]) for name in ("vu","Ju","vl","Jl"))!=quantum:
            raise ValueError("Different transition")
        pops,depth,_,_=coefficients(s)
        parts=[d*(g*pl-pu) for d,pl,pu in zip(depth,pops[l::63],pops[u::63],strict=True)]
        # Use the same multiplication order as the diameter audit. The
        # two halves of the diameter have identical Doppler weights.
        scale=A*wave**3
        if scale*math.fsum(parts)!=float(row["tau"]):
            raise ValueError("Inconsistent integrated diameter")
        for i,x in enumerate(parts):
            yield dict(step=k,line=line,shell=i+1,outer_cm=s["r"][i+1],temperature_K=s["T"][i],
                       cell_tau=0.5*scale*x,exterior_tau=0.5*scale*math.fsum(parts[i+1:]))


if __name__=="__main__":
    if len(sys.argv)<6:
        raise SystemExit(__doc__)
    writer=None
    for row in shell_depths(*map(Path,sys.argv[1:5]),list(map(int,sys.argv[5:]))):
        if writer is None:
            writer=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
