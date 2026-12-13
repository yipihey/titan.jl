"""Check physical intervals and controller counts in refine_cloud_step.jl output.

python3 -B scripts/refinement_cost.py RUN REFINEMENT_DIR > cost.csv
"""
import csv
import math
from pathlib import Path
import sys

from cloud_prefix import attributes, clock


def counts(path):
    return tuple(map(int,attributes(path,"/controller/n_accept",
                                    "/controller/n_reject_newton","/controller/n_reject_err")))


def interval(rows, start, end, n):
    """A bin can require several accepted steps, but must land exactly on its target."""
    t, i = start, 1
    for row in rows:
        target = end if i==n else start+(end-start)*(i/n)
        stop = float(row["time_s"])
        if (int(row["bin"])!=i or float(row["from_s"])!=t or float(row["target_s"])!=target
                or t+float(row["dt_used"])!=stop or not t < stop <= target
                or row["mode"]!="trbdf2"):
            raise ValueError("Mismatched refinement target, clock or integrator")
        t = stop
        if t == target:
            i += 1
    if t != end or i != n+1:
        raise ValueError("Missing accepted substep")


def cost(root, out):
    with (out/"resolution.csv").open() as f:
        results = list(csv.DictReader(f))
    with (out/"substeps.csv").open() as f:
        steps = list(csv.DictReader(f))
    k = int(results[0]["step"])
    prior = root/"ck"/f"ck_{k-1:09d}.h5"
    original = root/"ck"/f"ck_{k:09d}.h5"
    a, start, _ = clock(prior)
    b, end, _ = clock(original)
    if (a,b)!=(k-1,k) or not start < end or results[0]["bins"]!="1":
        raise ValueError("Invalid reference interval")
    prev = counts(prior)
    offset = last = 0
    for row in results:
        n = int(row["bins"])
        trial = out/f"bins-{n}.h5"
        accepted, rn, re = (x-y for x,y in zip(counts(trial),prev))
        if (n<=last or min(rn,re)<0 or accepted!=int(row["accepted"]) or accepted<n or
                int(row["step"])!=k or float(row["time_s"])!=end or
                (n==1 and (accepted!=1 or counts(trial)!=counts(original)))):
            raise ValueError("Inconsistent step counts or endpoint")
        sub = steps[offset:offset+accepted]
        if any(int(s["step"])!=k or int(s["bins"])!=n for s in sub):
            raise ValueError("Wrong step or subdivision")
        interval(sub,start,end,n)
        if clock(trial)!=(a+accepted,end,float(sub[-1]["dt_used"])):
            raise ValueError("Inconsistent checkpoint clock")
        yield dict(step=k,bins=n,accepted=accepted,rejected_newton=rn,rejected_error=re,
                   gmres=sum(int(s["gmres"]) for s in sub),
                   min_dt_s=min(float(s["dt_used"]) for s in sub),
                   max_dt_s=max(float(s["dt_used"]) for s in sub),
                   wall_s=math.fsum(float(s["wall_s"]) for s in sub),
                   allocated_bytes=sum(int(s["allocated_bytes"]) for s in sub))
        last, offset = n, offset+accepted
    if offset!=len(steps):
        raise ValueError("Unreported substeps")


if __name__ == "__main__":
    data = list(cost(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
