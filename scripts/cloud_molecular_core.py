"""Measure contiguous central gas with at least half its H nuclei in H₂.

Values come from checkpoint doubles. Check classification against the
saved profile precision separately. No interpolation at the outer face.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from compare_cloud_states import checkpoint_frames, shell_volume

M_SUN = 1.98847e33


def extent(fractions):
    if not fractions or not all(0 <= x <= 1 for x in fractions):
        raise ValueError("Invalid fraction of H nuclei in H₂")
    return next((i for i,x in enumerate(fractions) if x < 0.5), len(fractions))


def history(run, first, last):
    for frame, row, state in checkpoint_frames(run, first, last):
        x = state["x_chem_2"]
        r, m, rho = state["r"], state["m"], state["rho"]
        if r[0] != 0 or len(r) != len(x)+1 or len(m) != len(r):
            raise ValueError("Expected complete spherical grid from the origin")
        n = extent(x)
        rounded = extent(frame["xH2"])
        mass = math.fsum(rho[k]*shell_volume(r[k],r[k+1]) for k in range(n))
        yield dict(step=int(row["step"]),time_s=float(row["t_s"]),central_xH2=x[0],
                   origin_g=m[0],zones=n,profile_zones=rounded,radius_cm=r[n],
                   mass_msun=m[n]/M_SUN if n else 0.,
                   integrated_msun=mass/M_SUN,profile_boundary_cm=r[rounded],
                   profile_boundary_msun=m[rounded]/M_SUN if rounded else 0.)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("first", type=int)
    parser.add_argument("last", type=int)
    args = parser.parse_args()
    writer = None
    for row in history(args.run, args.first, args.last):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
