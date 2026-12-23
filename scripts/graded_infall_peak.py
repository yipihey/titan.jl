"""Check shared-face deceleration around the central 10^22 H nuclei/cm³ crossing."""
from fractions import Fraction
from itertools import pairwise
from math import fsum
from pathlib import Path
import sys

from audit_inner_density import M_H, X
from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume
from compare_line_profiles import write_table
from graded_density_pair import controls
from graded_force_rate import rates


def sample(roots):
    half, radii = controls(roots[0], roots[1])
    quarter, _ = controls(roots[0], roots[2])
    for root, indices, (start, stop) in zip(roots, (range(102), half, quarter),
                                            ((632,660), (630,652), (638,668)), strict=True):
        records, history = [], []
        for step in range(start, stop + 1):
            s = snapshot(root, step)
            if len(s.mass) != indices[-1] or s.state["r"][indices[1]] != radii[1]:
                raise ValueError("Different central sphere")
            time = Fraction(s.time) + Fraction(s.time_lo)
            n = X * fsum(s.mass[:indices[1]]) / (M_H * shell_volume(0, radii[1]))
            history.append((time,n))
            for face in range(1, 9):
                j = indices[face]
                records.append((time, dict(nz=len(s.mass), step=step, nH=n, face=face,
                                           r_cm=radii[face], **rates(s,j))))
        if not all(a < b and x < y for (a,x),(b,y) in pairwise(history)):
            raise ValueError("Expected increasing time and central density")
        ((a,x),(b,y)), = (p for p in pairwise(history) if p[0][1] < 1e22 <= p[1][1])
        epoch = a + Fraction((1e22-x)/(y-x)) * (b-a)
        for time, row in records:
            yield dict(seconds_from_crossing=float(time - epoch), **row)


if __name__ == "__main__":
    write_table(sys.stdout, list(sample(list(map(Path,sys.argv[1:])))))
