"""Describe consecutive positive surface samples, without interpolating the flag.

Input is a contiguous cloud_surface.jl history checked by check_cloud_surface.py.
A span measures first to last positive sample. The surrounding negative samples,
when available, give the wider bracketing window. Neither proves persistence
between samples or distinguishes unobserved transitions.
"""
import csv
from itertools import groupby
import math
import sys


def episodes(rows):
    def interval(i, j):
        return math.fsum(float(rows[k]["dt_s"]) for k in range(i+1, j+1))

    for i, r in enumerate(rows):
        if i and int(r["step"]) != int(rows[i-1]["step"])+1:
            raise ValueError("Nonconsecutive surface samples")
        if i and not 0 < float(r["dt_s"]) < math.inf:
            raise ValueError("Invalid accepted duration")
    for positive, indices in groupby(range(len(rows)), lambda i: int(rows[i]["edge"]) > 0):
        if not positive:
            continue
        ids = list(indices)
        a, b = ids[0], ids[-1]
        bracketed = a > 0 and b+1 < len(rows)
        yield dict(first=rows[a]["step"], last=rows[b]["step"], samples=len(ids),
                   span_s=interval(a,b), bracket_s=interval(a-1,b+1) if bracketed else None,
                   empty_core=sum(int(rows[i]["core"]) == 0 for i in ids),
                   min_mass_sun=min(float(rows[i]["M_surface"]) for i in ids),
                   max_mass_sun=max(float(rows[i]["M_surface"]) for i in ids))


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        records = list(episodes(list(csv.DictReader(f))))
    if not records:
        sys.exit("No positive surface sample")
    writer = csv.DictWriter(sys.stdout, fieldnames=records[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
