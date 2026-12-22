"""Summarize common-shell comparisons from check_inner_collapse.py --density-match."""
import csv
from collections import defaultdict
from math import fsum, isfinite
from pathlib import Path
import sys


def coverage(rows, inner=36, count=101):
    """Use absolute shell contributions so formation and destruction cannot cancel."""
    if [int(r["shell"]) for r in rows] != list(range(1,count+1)):
        raise ValueError("Expected every common shell once in radial order")
    a,b = ([float(r[key]) for r in rows] for key in ("base","fine"))
    if not all(map(isfinite,a+b)):
        raise ValueError("Invalid shell contribution")
    def norm(xs):
        return fsum(map(abs,xs))
    def ratio(x,y):
        return x/y if y else None
    d = [y-x for x,y in zip(a,b)]
    return dict(base_fraction=ratio(norm(a[:inner]),norm(a)),
                fine_fraction=ratio(norm(b[:inner]),norm(b)),
                inner_L1=ratio(norm(d[:inner]),norm(a[:inner])),
                full_L1=ratio(norm(d),norm(a)))


def compare(path):
    groups = defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f):
            if int(row["shell"]) != 0:
                groups[int(row["logn"]),row["field"]].append(row)
    for n in sorted({n for n,key in groups}):
        for key in ("mass_g","line_erg_s","net_molecules_s"):
            yield dict(logn=n,match=path.stem,field=key,**coverage(groups[n,key]))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    rows = [r for name in ("moments.csv","matched.csv") for r in compare(root/name)]
    if not rows or {r["logn"] for r in rows if r["match"]=="moments"} != {
            r["logn"] for r in rows if r["match"]=="matched"}:
        raise ValueError("Different or empty milestone sets")
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
