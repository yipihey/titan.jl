"""Compare resolved momentum changes to sampled forces on fixed interior faces.

python3 -B scripts/cloud_impulse.py RUN FIRST_STEP LAST_STEP FACE [...] > impulse.csv
Face numbers denote one-based shells at their outer edge. FIRST_STEP is the
first interval to include, so the initial profile is at FIRST_STEP - 1.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_acoustics import dual_mass, fixed_steps
from force_window import saved_frames, TERMS


def sample(state, frame, face):
    m = dual_mass(state,face)
    forces = {k:m*frame["mom_"+k][face-1] for k in TERMS}
    if not m > 0 or not all(map(math.isfinite,forces.values())):
        raise ValueError("Missing face force or mass")
    return m, state["u"][face], forces


def increments(left,right,dt):
    """Impulse in g cm/s from two published endpoints. No stage reconstruction."""
    if not 0 < dt < math.inf:
        raise ValueError("Invalid interval")
    return {k:(left[k]+right[k])*dt/2 for k in TERMS}


def velocity_budget(start, end, impulses):
    m0,u0,_ = start
    m,u,_ = end
    # m u - m0 u0 = m (u-u0) + (m-m0) u0.
    terms = {k:math.fsum(v[k] for v in impulses)/m for k in TERMS}
    correction = (m0-m)*u0/m
    return dict(initial_mass_g=m0,final_mass_g=m,u0_cm_s=u0,u_cm_s=u,
                du_cm_s=u-u0,mass_term=correction,**terms,
                residual_cm_s=math.fsum((u,-u0,-terms["net"],-correction)))


def impulse(root,first,last,faces):
    if not 1 <= first <= last or not faces or len(set(faces)) != len(faces):
        raise ValueError("Expected accepted steps and distinct interior faces")
    (_,time,frame), = saved_frames(root,first-1,first-1)
    sums = {i:[] for i in faces}
    for k,t,stop,dt,prev,state,f in fixed_steps(root,first,last):
        if k == first:
            if time != t:
                raise ValueError("Mismatched initial frame time")
            initial = {i:sample(prev,frame,i) for i in faces}
            before = initial
        now = {i:sample(state,f,i) for i in faces}
        for i in faces:
            sums[i].append(increments(before[i][2],now[i][2],dt))
        before = now
    for i in faces:
        yield dict(first=first,last=last,start_s=time,end_s=stop,shell=i,
                   radius_cm=state["r"][i],**velocity_budget(initial[i],now[i],sums[i]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("last",type=int)
    parser.add_argument("faces",type=int,nargs="+")
    args = parser.parse_args()
    rows = list(impulse(args.run,args.first,args.last,args.faces))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
