"""Compare the local uniform-gas Jeans wavelength with radial cell widths.

python3 -B scripts/cloud_resolution.py RUN STEP [STEP ...] > shells.csv
Use full checkpoint radii, gas densities and velocities, plus the Mach
number exported by Titan. Zero mean speed gives no sound speed estimate.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from compare_cloud_forces import snapshot
from force_window import G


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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("steps",nargs="+",type=int)
    args = parser.parse_args()
    writer = None
    for step in args.steps:
        for row in resolution(step,snapshot(args.run,step)):
            if writer is None:
                writer = csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
