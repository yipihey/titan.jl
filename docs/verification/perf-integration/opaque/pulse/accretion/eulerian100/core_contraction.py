"""Compare contraction at fixed enclosed gas mass during the central density plateau."""
from bisect import bisect_left
import csv
import hashlib
import math
from pathlib import Path
import sys

from collapse import track
from compare import rows
from contraction import timed
from profiles import MSUN, RSUN, checkpoint, shell

ANCHORS = (175, 200, 225)
MASSES = (1e-6, 1e-5, 1e-4, 1e-3, 2e-3, 4e-3)


def radius(m, r, target):
    """Invert enclosed mass assuming uniform density in each finite volume."""
    j = bisect_left(m, target)
    if j == 0 or j == len(m):
        raise ValueError("mass outside grid")
    f = (target-m[j-1])/(m[j]-m[j-1])
    return ((1-f)*r[j-1]**3 + f*r[j]**3)**(1/3)


def bands(sample, nz):
    step, density, temperature, _, _, root = sample
    path, (m, r, rho, temp) = checkpoint(root, step, nz, ("m","r","rho","T"))
    if not (len(m)==len(r)==nz+1 and len(rho)==len(temp)==nz and m[0]==r[0]==0
            and math.isclose(density, rho[0], rel_tol=1e-6)
            and math.isclose(temperature, temp[0], rel_tol=1e-6)):
        raise ValueError(f"history mismatch at {path}")
    for j,d in enumerate(rho):
        dm = 4*math.pi/3*d*(r[j+1]**3-r[j]**3)
        if d<=0 or dm<=0 or not math.isclose(dm, m[j+1]-m[j], rel_tol=1e-6):
            raise ValueError(f"invalid shell {j+1} at {path}")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    lo = 0.
    for hi in MASSES:
        mean, count = shell(m, temp, lo*MSUN, hi*MSUN)
        yield lo, hi, radius(m,r,hi*MSUN)/RSUN, mean, count, digest
        lo = hi


def pairs(coarse, fine):
    """Start both clocks at the first passage of the first anchor's density."""
    first = next(s for s in coarse if s[0]==ANCHORS[0])
    a = dict((s[0], (t,s)) for t,s in timed(coarse,100,first[1]) if s[0] in ANCHORS)
    if a[first[0]][0] != 0:
        raise ValueError("anchor is not the first density crossing")
    b = list(timed(fine,209,first[1]))
    before = next(s for s in fine if s[0]==b[0][1][0]-1)
    dt = next(float(r["dt_s"]) for r in rows(b[0][1][-1]/"solver.csv")
              if int(r["step"])==b[0][1][0])
    b.insert(0,(b[0][0]-dt,before))
    for anchor in ANCHORS:
        age, sample = a[anchor]
        yield anchor, "anchor", 100, age, sample
        for name, condition in (("age", lambda t,s: t>=age),
                                ("density", lambda t,s: s[1]>=sample[1])):
            i = next(i for i,(t,s) in enumerate(b) if condition(t,s))
            if not i:
                raise ValueError("no lower bracket")
            for t,s in b[i-1:i+1]:
                yield anchor, name, 209, t, s


if __name__ == "__main__":
    fresh, parent, branch = map(Path,sys.argv[1:])
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow("anchor match nz age_s step rho_c Tc_K lo_Msun hi_Msun R_hi_Rsun mean_T_K cells sha256".split())
    for anchor, match, n, age, s in pairs(list(track(fresh,100,branch)), list(track(parent,209,branch))):
        for band in bands(s,n):
            out.writerow([anchor,match,n,age,*s[:3],*band])
