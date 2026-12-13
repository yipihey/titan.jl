"""Compare motion of the outward velocity maximum with u − c_s on a fixed grid.

Use the first contiguous sequence of positive maxima through the requested
step. Location sensitivity moves each endpoint halfway to an adjacent face.
It is neither a confidence interval nor a bound on a continuum extremum.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
from compare_cloud_forces import snapshot
from cloud_acoustics import sound_speed


def crest(snap):
    r,u = snap.state["r"],snap.state["u"]
    if len(r)!=len(u) or not all(map(math.isfinite,u)):
        raise ValueError("Invalid velocity profile")
    j = max(range(1,len(u)),key=u.__getitem__)
    if u[j]<=0:
        return None
    if j==len(u)-1 or u.count(u[j])!=1:
        raise ValueError("Require a unique interior maximum")
    # Recover the EOS sound speed from the two adjacent shell Mach
    # numbers. The explorer stores Mach as Float32. Use the original
    # face speeds in the numerator, in cm/s.
    def acoustic(k):
        v = 0.5*(u[k]+u[k+1])
        cs = sound_speed(snap.frame,snap.state,k)
        if cs is None:
            raise ValueError("Cannot infer local sound speed")
        return v-cs
    return dict(face=j,r_cm=r[j],inner_cm=0.5*(r[j-1]+r[j]),outer_cm=0.5*(r[j]+r[j+1]),
                peak_cm_s=u[j],inward_cm_s=0.5*(acoustic(j-1)+acoustic(j)))


def speeds(points):
    start = points[0]
    integral = 0.
    for a,b in zip(points,points[1:]):
        elapsed = b["time_s"]-start["time_s"] + (b["time_lo_s"]-start["time_lo_s"])
        dt = b["time_s"]-a["time_s"] + (b["time_lo_s"]-a["time_lo_s"])
        if not dt>0 or b["step"]!=a["step"]+1:
            raise ValueError("Missing or reversed interval")
        integral += 0.5*dt*(a["inward_cm_s"]+b["inward_cm_s"])
        yield dict(**b,first_step=start["step"],first_r_cm=start["r_cm"],elapsed_s=elapsed,
                   pattern_cm_s=(b["r_cm"]-start["r_cm"])/elapsed,
                   low_cm_s=(b["inner_cm"]-start["outer_cm"])/elapsed,
                   high_cm_s=(b["outer_cm"]-start["inner_cm"])/elapsed,
                   acoustic_cm_s=integral/elapsed)


def history(root,last):
    points = []
    for step in range(last+1):
        snap = snapshot(root,step)
        if step==0:
            grid = snap.state["r"]
        if grid!=snap.state["r"]:
            raise ValueError("Grid changed")
        loc = crest(snap)
        if loc is not None:
            points.append(dict(step=step,time_s=snap.time,time_lo_s=snap.time_lo,**loc))
        elif points:
            raise ValueError("Outward maximum disappeared")
    if len(points)<2:
        raise ValueError("Need at least two positive samples")
    return list(speeds(points))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("last",type=int)
    rows = history(**vars(parser.parse_args()))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
