"""Bracket central H2 depletion using accepted states and local step durations."""
import csv
import math
from collections import Counter
from pathlib import Path
import sys

from cloud_curvature import curvature
from compare import rows
from dissociation_modes import samples


def depletion(stream, targets=(.9, .8, .5, .2, .1)):
    if len(targets) < 2 or not all(1 >= a > b >= 0 for a,b in zip(targets, targets[1:])):
        raise ValueError("expected decreasing molecular fractions")
    previous = start = None
    index = 0
    window = []
    for step, row in enumerate(stream, 1):
        i, mode, dt, wall, rho, temp, x, hp = row
        if i != step or not all(map(math.isfinite, row[2:])) or min(dt,wall,rho,temp)<=0 or not 0<=x<=1:
            raise ValueError(f"invalid sample {i}")
        if rho < 1e-8 and previous is None:
            continue
        if mode != "trbdf2":
            raise ValueError("unexpected integration mode")
        if start is not None:
            window.append(row)
        target = targets[index]
        if x <= target:
            if previous is None or (index+1<len(targets) and x<=targets[index+1]):
                raise ValueError("unresolved molecular crossing")
            f = (previous[6]-target)/(previous[6]-x)
            if start is not None:
                first, start_remaining = start
                interior = math.fsum(r[2] for r in window[:-1])
                duration = interior + start_remaining + f*dt
                yield (targets[index-1],target,first[0]+1,i,len(window),
                       interior,duration,interior+first[2]+dt,
                       math.fsum(r[3] for r in window),
                       previous[4],rho,previous[5],temp,
                       max(abs(a[6]-b[6]) for a,b in zip([first]+window,window)))
            start = row, (1-f)*dt
            window = []
            index += 1
            if index==len(targets):
                return
        previous = row
    raise ValueError("incomplete depletion history")


def audit(parent):
    accepted = {}
    for r in rows(parent/"step_errors.csv"):
        i = int(r["step"])
        if not 343<=i<=590 or r["accepted"]!="true":
            continue
        key = r["family"], int(r["component"])
        if key not in (("rho",0), ("T",0), ("x",2)) or i in accepted:
            raise ValueError(f"unexpected controlling field at {i}")
        offset = float(r["scale"])
        states = (float(r[k]) for k in ("before","mid","after"))
        peak = float(r["weight"])*curvature(states,float(r["rtol"]),offset)
        if not math.isclose(peak,float(r["value"]),rel_tol=1e-9):
            raise ValueError(f"curvature mismatch at {i}")
        accepted[i] = (key[0],peak,float(r["dt_s"]))
    counts = Counter()
    for r in rows(parent/"solver.csv"):
        i = int(r["step"])
        if 343<=i<=590:
            field,peak,dt = accepted.pop(i)
            if (dt!=float(r["dt_s"]) or r["next_limiter"]!="controller" or
                    not math.isclose(peak,float(r["error_estimate"]),rel_tol=1e-9)):
                raise ValueError(f"inconsistent controller at {i}")
            counts[field]+=1
    if accepted or sum(counts.values())!=248:
        raise ValueError("missing step")
    return counts


if __name__=="__main__":
    fresh,parent = map(Path,sys.argv[1:])
    print(audit(parent),file=sys.stderr)
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("nz x_start x_end first last steps lower_s linear_s upper_s wall_s rho_before rho_after T_before T_after max_abs_dx".split())
    for n,path in [(100,fresh),(209,parent)]:
        for row in depletion(samples(path,n)):
            writer.writerow([n,*(f"{v:.10g}" for v in row)])
