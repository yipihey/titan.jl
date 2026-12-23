"""Compare the first hot central peak on the 101, 137 and 209 shell grids."""
import argparse
import csv
from math import fsum
from pathlib import Path
import sys

from compare_cloud_states import read, shell_volume


def samples(roots):
    radius = None
    for root, step, count, nz in zip(roots, (701, 688, 728), (1, 2, 4), (101, 137, 209), strict=True):
        for i in range(step - 1, step + 3):
            _, (time, low), s = read(root / f"ck/ck_{i:09d}.h5", include_h2=False, precise=True)
            r = s["r"]
            if radius is None:
                radius = r[count]
            if len(r) != nz + 1 or r[0] != 0 or r[count] != radius:
                raise ValueError("Central sphere differs across grids")
            volumes = [shell_volume(r[j], r[j+1]) for j in range(count)]
            masses = [v * fsum((s["rho"][j], s["rho_lo"][j])) for j, v in enumerate(volumes)]
            mass = fsum(masses)
            yield dict(nz=nz, step=i, time_s=time, time_lo_s=low, radius_cm=radius,
                       rho_c=s["rho"][0], T_c=s["T"][0], rho_mean=mass / fsum(volumes),
                       T_mass_K=fsum(m * s["T"][j] for j, m in enumerate(masses)) / mass,
                       u_face_cm_s=s["u"][count])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs=3, type=Path, help="Run 106, 107 and 110 directories in order")
    rows = list(samples(parser.parse_args().runs))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
