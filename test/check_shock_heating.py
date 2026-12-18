"""Compare the viscous force from the stress divergence with the saved explorer field."""
from itertools import groupby
from math import fsum, isfinite, pi
from pathlib import Path
from struct import pack, unpack
import sys

from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import save
from force_window import saved_frames


def profile(root, source):
    frames=saved_frames(root,1059,1185,precise=True)
    groups=groupby(rows(source),lambda s:s["step"])
    for (step,_,frame),(index,group) in zip(frames,groups,strict=True):
        shells=list(group)
        observed=frame["mom_viscosity"]
        check(index==step and len(shells)==len(observed)==101,"Unexpected Run 99 grid")
        lever=[]
        heat=[]
        inner=0.
        for i,s in enumerate(shells,1):
            check(s["zone"]==i and s["r"]>inner and s["mass"]>0 and s["heat"]>=0,
                  "Invalid radial profile")
            lever.append(((inner+s["r"])/2)**3*s["stress"])
            heat.append(s["heat"])
            inner=s["r"]
        for i,(a,b) in enumerate(zip(shells,shells[1:])):
            # The final prescribed face has no momentum equation.
            force=4*pi/a["r"]*(lever[i]-lever[i+1])
            accel=2*force/(a["mass"]+b["mass"])
            check(isfinite(accel) and unpack("<f",pack("<f",accel))[0]==observed[i],
                  f"Viscous acceleration mismatch at step {step} outside zone {i+1}")
        total=fsum(heat)
        check(total>0 and heat[0]==0,"Unexpected dissipation")
        i=max(range(len(heat)-1),key=lambda j:heat[j]+heat[j+1])
        yield dict(step=step,pair_start=i+1,pair_share=fsum(heat[i:i+2])/total,
                   **{f"through_{k}":fsum(heat[:k])/total for k in (15,16,17,18)})


if __name__=="__main__":
    root,source,out=map(Path,sys.argv[1:])
    save(out,profile(root,source))
