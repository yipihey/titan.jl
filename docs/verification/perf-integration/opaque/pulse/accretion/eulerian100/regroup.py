"""Restrict the same state to wider shells with no evolution or face interpolation."""
import csv
import math
import sys
from pathlib import Path

from compare import rows
from gravity import audit
from profiles import checkpoint


def restrict(data, stride, offset):
    m, r, u, rho = data
    ids = [0, *range(1+offset, len(r)-1, stride), len(r)-1]
    mass, radii, velocity = ([q[i] for i in ids] for q in (m, r, u))
    # Volume-average density independently of the stored face masses.
    density = []
    for a, b in zip(ids, ids[1:]):
        total = math.fsum(rho[k]*(r[k+1]**3-r[k]**3) for k in range(a,b))
        if not math.isclose(4*math.pi/3*total, m[b]-m[a], rel_tol=1e-6):
            raise ValueError("inconsistent restricted shell mass")
        density.append(total/(r[b]**3-r[a]**3))
    return mass, radii, velocity, density


def compare(data):
    m, r, u, rho = data
    peak = min(range(len(u)), key=u.__getitem__)
    for stride in (1, 2, 4):
        for offset in range(stride):
            coarse = restrict(data, stride, offset)
            radii = coarse[1]
            faces = [j for j in range(1,len(radii)-1) if radii[j] <= 2*r[peak]]
            work, rate, gap, absolute = audit(*coarse, faces)
            yield [stride, offset, len(faces), work, rate, gap, absolute, gap/work]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("anchor step stride offset faces force_power binding_rate gap abs_gap gap_fraction".split())
    for row in rows(Path(__file__).with_name("contraction.csv")):
        if row["match"] == "age":
            step = int(row["step"])
            _, data = checkpoint(Path(sys.argv[1]), step, 209, ("m", "r", "u", "rho"))
            for result in compare(data):
                writer.writerow([row["anchor"], step, *result])
