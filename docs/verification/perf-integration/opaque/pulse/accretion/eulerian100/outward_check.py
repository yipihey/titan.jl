"""Verify the actual ABN02 initial grid and common mass coordinates before continuation."""
import json
import math
from pathlib import Path
import sys

from frozen_ramp import ramp
from outward import extend
from profiles import checkpoint


def verify(base, trial, blocks):
    if blocks not in (0,1,2,3):
        raise ValueError("unsupported grid")
    m,r,u = base
    mass,radius,velocity = trial
    expected = extend(r,blocks,True) if blocks else ramp(r,4)
    if not (len(r)==len(m)==len(u)==210 and len(expected)==len(mass)==len(radius)==len(velocity)):
        raise ValueError("unexpected mesh size")
    if not all(math.isfinite(x) for a in trial for x in a):
        raise ValueError("nonfinite initial data")
    if radius[0]!=0 or mass[0]!=0 or velocity[0]!=0:
        raise ValueError("invalid centre")
    for a in (radius,mass):
        if any(x>=y for x,y in zip(a,a[1:])):
            raise ValueError("nonmonotone shells")
    radial = max(abs(x/y-1) for x,y in zip(radius[1:],expected[1:]))
    # Only compare original faces outside the modified interval.
    left,right = (144,144+5*blocks) if blocks else (140,148)
    common = [(i,i) for i in range(1,left+1)] + [(i,i+3*blocks) for i in range(right,len(r))]
    dm = max(abs(mass[j]/m[i]-1) for i,j in common)
    du = max(abs(velocity[j]-u[i]) for i,j in common)
    if radial>1e-13 or dm>1e-10 or du>1e-7:
        raise ValueError(f"initial grid mismatch {radial=} {dm=} {du=}")
    return dict(nz=len(radius)-1, common_nonzero_faces=len(common),
                max_relative_radius=radial, max_relative_mass=dm, max_du_cm_s=du)


def check(base, trial, blocks):
    for name in ("config.toml","boundary.toml"):
        if (base/name).read_bytes() != (trial/name).read_bytes():
            raise ValueError(f"different {name}")
    def initial(root,nz):
        return checkpoint(root,0,nz,("m","r","u"))[1]
    return verify(initial(base,209),initial(trial,209+3*blocks),blocks)


if __name__=="__main__":
    print(json.dumps(check(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))))
