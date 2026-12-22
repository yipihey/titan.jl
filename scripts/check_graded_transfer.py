"""Validate frozen transfer output and compare equal ray budgets."""
from collections import defaultdict
import csv
from math import fsum, isfinite, isclose
from pathlib import Path
import sys


def records(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def key(row):
    return tuple(int(row[k]) for k in ("step","n","a","f"))


def check(root,grid=False):
    shells = defaultdict(list)
    for r in records(root/"shells.csv"):
        s = shells[key(r)]
        if int(r["i"]) != len(s)+1 or not isfinite(float(r["loss"])):
            raise ValueError("Bad shell index or loss")
        s.append(float(r["loss"]))
    trials = {}
    for row in records(root/"transfer.csv"):
        index = key(row)
        k,n,a,f = index
        if index in trials or int(row["rays"]) != 101*n*a or int(row["niters"])<=0:
            raise ValueError("Invalid transfer or ray count")
        trials[index] = row
    cases = ({(n,a,2) for n in (1,2,4) for a in (1,2,4,8)} if grid else
             {(1,1,2),(1,2,2),(1,4,2),(1,1,4),(2,1,2),(2,2,2),(4,1,2)})
    steps = sorted({k for k,*_ in trials})
    if not steps or set(trials)!={(k,*case) for k in steps for case in cases} or set(trials)!=set(shells):
        raise ValueError("Incomplete transfer grid")
    for index,row in trials.items():
        k,n,a,f = index
        base = (k,1,1,2)
        s,b = shells[index],shells[base]
        if len(s)!=101 or row["sha"]!=trials[base]["sha"]:
            raise ValueError("Changed input checkpoint or grid")
        esc,ref = float(row["escape"]),float(trials[base]["escape"])
        diff = [x-y for x,y in zip(s,b,strict=True)]
        # Compare Python's accurate sums with Julia's reductions over 101 terms.
        for name,val in dict(gap=(fsum(s)-esc)/fsum(map(abs,s)),shift=(esc-ref)/abs(ref),
                             L1=fsum(map(abs,diff))/fsum(map(abs,b))).items():
            if not isfinite(val) or not isclose(val,float(row[name]),abs_tol=101*sys.float_info.epsilon,rel_tol=0):
                raise ValueError(f"Inconsistent {name} at {index}")
    def pairs():
        if not grid:
            for rays in (2,4):
                yield "equal",1,rays,rays,1
            return
        for n,a,_ in sorted(cases):
            if a<8:
                yield "angle",n,a,n,2*a
            if n<4:
                yield "radial",n,a,2*n,a
                if a>1:
                    yield "equal",n,a,2*n,a//2

    for k in steps:
        for label,n,a,m,b in pairs():
            x,y = (k,n,a,2),(k,m,b,2)
            if trials[x]["bins"]!=trials[y]["bins"]:
                raise ValueError("Frequency grid changed")
            p,q = float(trials[x]["escape"]),float(trials[y]["escape"])
            d = [b-a for a,b in zip(shells[x],shells[y],strict=True)]
            row = dict(step=k,rays=101*n*a,escape_difference=(q-p)/abs(p),
                       shell_L1=fsum(map(abs,d))/fsum(map(abs,shells[x])),
                       peak_shell=1+max(range(len(d)),key=lambda i:abs(d[i])))
            if grid:
                row.update(axis=label,n=n,a=a,next_n=m,next_a=b,next_rays=101*m*b)
            yield row


if __name__ == "__main__":
    rows = list(check(Path(sys.argv[1]),grid="--grid" in sys.argv[2:]))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
