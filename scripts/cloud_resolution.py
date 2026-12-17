"""Compare the local uniform-gas Jeans wavelength with radial cell widths.

python3 -B scripts/cloud_resolution.py RUN STEP [STEP ...] > shells.csv
Use full checkpoint radii, gas densities and velocities, plus the Mach
number exported by Titan. Zero mean speed gives no sound speed estimate.
With --dissociation summarize the connected central region of net
chemical destruction and the forces at its outer face.
For a continuation supply --initial-root with the original step-zero run.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from compare_cloud_forces import snapshot
from force_window import G, TERMS
from cloud_chemistry import rate
from red_profile import cooling_peak
from red_reversal import contrasts


def resolution(step, snap):
    s = snap.state
    r, u, density = s["r"], s["u"], s["rho"]
    if r[0] != 0 or len(r) != len(u) or len(r) != len(density)+1:
        raise ValueError("Expected a spherical grid starting at zero")
    peak = density.index(max(density))
    for i, (rho, mach) in enumerate(zip(density,snap.frame["cv_mach"],strict=True)):
        dr = r[i+1]-r[i]
        speed = abs((u[i]+u[i+1])/2)
        if not (0 < dr < math.inf and 0 < rho < math.inf and math.isfinite(speed)):
            raise ValueError("Invalid shell")
        cs = length = ratio = None
        if speed and 0 < mach < math.inf:
            cs = speed/mach
            tff = math.sqrt(3*math.pi/(32*G*rho))
            length = math.sqrt(32/3)*cs*tff
            ratio = length/dr
        yield dict(step=step,zone=i+1,peak=int(i==peak),rho_g_cm3=rho,outer_cm=r[i+1],
                   dr_cm=dr,cs_cm_s=cs,jeans_cm=length,jeans_over_dr=ratio)


def destruction(step,snap):
    """The last losing shell determines the outer face. Exclude detached layers."""
    rows = list(resolution(step,snap))
    s,f = snap.state,snap.frame
    n = len(rows)
    end = next((k for k in range(n) if rate(f,"net",k)>=0),n)
    measured = [r for r in rows[:end] if r["jeans_over_dr"] is not None]
    worst = min(measured,key=lambda r:r["jeans_over_dr"],default=None)
    # Only interior faces carry all momentum terms. At the boundary of
    # the grid we can still report the mass and radius.
    forces = {key:f["mom_"+key][end-1] if 0<end<n else None for key in TERMS}
    if any(x is not None and not math.isfinite(x) for x in forces.values()):
        raise ValueError("Missing force at the dissociation edge")
    yield dict(step=step,time_s=snap.time,time_lo_s=snap.time_lo,origin_cm=s["r"][0],
               origin_g=s["m"][0],origin_cm_s=s["u"][0],centre_K=s["T"][0],
               first_minus_second_K=s["T"][0]-s["T"][1],**contrasts(snap),**cooling_peak(snap),
               loss_shells=end,outer_cm=s["r"][end],mass_g=math.fsum(snap.mass[:end]),
               measured_shells=len(measured),min_zone=worst["zone"] if worst else None,
               min_jeans_over_dr=worst["jeans_over_dr"] if worst else None,**forces)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("steps",nargs="+",type=int)
    parser.add_argument("--dissociation",action="store_true")
    parser.add_argument("--initial-root",type=Path)
    args = parser.parse_args()
    evaluate = destruction if args.dissociation else resolution
    writer = None
    for step in args.steps:
        for row in evaluate(step,snapshot(args.run,step,initial_root=args.initial_root)):
            if writer is None:
                writer = csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
