"""Compare 209-zone temperature profiles at the exact archived refinement clock."""
import csv
import sys
from pathlib import Path

from compare import rows
from profiles import MSUN, profile, shell


def summarize(root):
    config = (root / "config.toml").read_text().splitlines()
    tol = next(line.split("=")[1].strip() for line in config if line.startswith("dterr_rtol ="))
    row = next(r for r in rows(root / "diagnostics.csv")
               if float(r["time_s"]) == 136594465467000 and float(r["time_lo_s"]) == 0)
    step = int(float(row["step"]))
    state = dict(step=step, mass=float(row["M_surface"]), temp=float(row["T_c"]))
    m, _, temp, _, j, digest = profile(root, state, 209)
    edges = [f*m[j] for f in (0, .01, .1, .5, 1)]
    means = [shell(m, temp, a, b)[0] for a, b in zip(edges, edges[1:])]
    return [tol, step, m[j]/MSUN, temp[0], *means, digest]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("rtol step mass_Msun Tc_K T0_1pct_K T1_10pct_K T10_50pct_K T50_100pct_K checkpoint_sha256".split())
    for path in sys.argv[1:]:
        writer.writerow(summarize(Path(path)))
