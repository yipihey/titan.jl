"""Validate both D1 ladders and write compact worst-row reports."""
import csv
from itertools import product
import math
from pathlib import Path
import sys

from production_slopes import worst

FRONT = (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5)
CLOUD = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9)
PHASES = (0., math.pi/2)
NODES = range(1,102)


def checked(data, fields):
    row = next(data, None)
    if row is None or not all(math.isfinite(float(v)) for v in row.values()):
        raise ValueError("Missing or nonfinite derivative")
    if any(float(row[key]) != value for key,value in fields.items()):
        raise ValueError("Unexpected derivative sequence")
    return row


def flagged(row, metric):
    errors = [abs(row[h][metric]) for h in FRONT]
    return min(errors) >= 1e-6 or min(max(a,b) for a,b in zip(errors,errors[1:])) >= 1e-5


def front(data):
    factors = (4096,262144,16777216)
    for tdc,phase in product((0,1),PHASES):
        positions = list(product(range(1,43+tdc),NODES))
        results = {m:{p:{} for p in positions} for m in factors}
        for h,m in product(FRONT,factors):
            for eq,j in positions:
                r = checked(data,dict(tdc=tdc,phase=phase,h=h,factor=m,eq=eq,node=j))
                fd,ad,change,scale,raw,new = (float(r[k]) for k in
                    ("fd","ad","roundoff","scale","raw","corrected"))
                if (scale <= 0 or abs(fd-ad)/scale != raw or ((fd-change)-ad)/scale != new):
                    raise ValueError("Inconsistent rounding correction")
                results[m][eq,j][h] = dict(raw=raw,corrected=new)
        for m,metric in product(factors,("raw","corrected")):
            rows=results[m]
            for label,selection in (("T",{j:rows[5,j] for j in NODES}),("all",rows)):
                stats=worst(selection,metric,FRONT)
                failed = sum(flagged(r,metric) for r in selection.values())
                yield dict(tdc=tdc,phase=phase,factor=m,rows=label,flagged=failed,**stats)


def cloud(data):
    for phase in PHASES:
        results={eq:{j:{} for j in NODES} for eq in (6,9,13)}
        for h,eq,j in product(CLOUD,results,NODES):
            results[eq][j][h] = checked(data,dict(phase=phase,h=h,eq=eq,node=j))
        for eq,rows in results.items():
            for name in ("raw","work","bezier","both"):
                yield dict(phase=phase,eq=eq,**worst(rows,name,CLOUD))


def report(path, reduce):
    with Path(path).open() as stream:
        data=csv.DictReader(stream)
        summary=list(reduce(data))
        if next(data,None) is not None:
            raise ValueError("Trailing derivative data")
        return summary


if __name__=="__main__":
    mode, path = sys.argv[1:]
    table = report(path, {"front":front,"cloud":cloud}[mode])
    out = csv.DictWriter(sys.stdout,fieldnames=table[0],lineterminator="\n")
    out.writeheader()
    out.writerows(table)
