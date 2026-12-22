"""Read a committed prefix of a Titan Explorer performance history."""
import argparse, csv, math
from statistics import median
from pathlib import Path


def read(path, end):
    with path.open(newline="") as f:
        data = csv.DictReader(f)
        for i in range(1, end+1):
            r = next(data, None)
            if not r or None in r.values() or int(r["step"]) != i:
                raise ValueError(f"Missing or repeated step {i}")
            elapsed, dt = float(r["wall_s"]), float(r["dt_s"])
            it, rn, re = (int(r[k]) for k in ("newton_iters", "rej_newton", "rej_err"))
            if not (0 < dt < math.inf and 0 < elapsed < math.inf and min(it,rn,re)>=0):
                raise ValueError(f"Invalid step {i}")
            yield i, elapsed, dt, it, rn, re


def summarize(rows, first, last):
    selected = rows[first-1:last]
    if not 1<=first<=last<=len(rows):
        raise ValueError("Range lies outside prefix")
    total = math.fsum(r[1] for r in selected)
    physical = math.fsum(r[2] for r in selected)
    for group, condition in (
        ("all", lambda n,e: True),
        ("clean", lambda n,e: n==e==0),
        ("nonlinear",lambda n,e: n>0 and e==0),
        ("error",lambda n,e: e>0 and n==0),
        ("both",lambda n,e:n>0 and e>0),
    ):
        sample=[r for r in selected if condition(*r[4:])]
        if not sample:
            continue
        _,wall,dt,it,rn,re = zip(*sample)
        cost, gain = math.fsum(wall),math.fsum(dt)
        yield dict(first=first,last=last,group=group,steps=len(it),newton_rejects=sum(rn),
                   error_rejects=sum(re),accepted_iters_median=median(it),
                   wall_median_s=median(wall),wall_max_s=max(wall),wall_s=cost,
                   physical_s=gain,wall_share=cost/total,advance_share=gain/physical,
                   sim_s_per_wall_s=gain/cost)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("perf",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("endpoints",type=int,nargs="+",help="Inclusive last step of each consecutive interval")
    a=p.parse_args()
    rows=list(read(a.perf,max(a.endpoints)))
    summary=[r for start,stop in zip([0]+a.endpoints,a.endpoints)
             for r in summarize(rows,start+1,stop)]
    with a.out.open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=summary[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)
