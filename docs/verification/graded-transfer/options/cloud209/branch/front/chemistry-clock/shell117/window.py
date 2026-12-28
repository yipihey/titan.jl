"""Report the winning curvature family separately from nonlinear failures."""
import csv
from collections import Counter
from math import fsum
from pathlib import Path
import sys


def window(root,lo,hi):
    def selected(file):
        with (root/file).open() as f:
            return [r for r in csv.DictReader(f) if lo<=int(r["step"])<=hi]
    steps = selected("solver.csv")
    peaks = [r for r in selected("step_errors.csv") if r["accepted"]=="true"]
    for rows in (steps,peaks):
        if [int(r["step"]) for r in rows]!=list(range(lo,hi+1)):
            raise ValueError("Expected one TR-BDF2 result per step")
    count = Counter((r["family"],r["component"]) for r in peaks)
    h2,optical = count["x","2"],count["E","2"]
    def total(key):
        return fsum(float(r[key]) for r in steps)
    return dict(first=lo,last=hi,h2=h2,optical=optical,other=len(steps)-h2-optical,
                **{k:total(k) for k in ("dt_s","wall_s","newton","rejected_newton",
                                       "rejected_error","h2_transfers")})


if __name__=="__main__":
    rows = [window(Path(sys.argv[1]),lo,hi) for lo,hi in
            [(4203,4463),(4377,4476),(4464,4476)]]
    writer = csv.DictWriter(sys.stdout,rows[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
