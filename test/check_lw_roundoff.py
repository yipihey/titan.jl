"""Re-evaluate the stored LW curvature for the reported shell only."""
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys

from cloud_retry_cost import GAMMA
from compare_projection_window import records, save


def curvature(row):
    # The same endpoint offset enters all three logs. Subtracting
    # log(offset) first makes the expression insensitive to its units.
    a,b,c,offset,weight,rtol = (float(row[k]) for k in
                              ("before","mid","after","scale","weight","rtol"))
    if not (min(a,b,c,weight)>=0 and min(offset,rtol)>0):
        raise ValueError("Invalid radiation curvature input")
    left = math.log1p((b-a)/(offset+a))
    right = math.log1p((c-b)/(offset+b))
    stable = weight*abs(right-((1-GAMMA)/GAMMA)*left)/(3*rtol)
    with localcontext() as ctx:
        # Resolve the ~1e-18 differences in these rows, with ample
        # additional digits for the second divided difference.
        ctx.prec = 64
        x,y,z,s,w,t,g = map(Decimal.from_float,(a,b,c,offset,weight,rtol,GAMMA))
        l,m,h = ((s+v).ln() for v in (x,y,z))
        reference = w*(1-g)/3*abs((h-m)/(1-g)-(m-l)/g)/t
    return dict(step=int(row["step"]),shell=int(row["k"]),recorded=float(row["value"]),
                log1p=stable,decimal=float(reference),timestep_max=float(row["emax"]))


if __name__=="__main__":
    source,target = map(Path,sys.argv[1:])
    save(target,(curvature(r) for r in records(source) if r["family"]=="E3"))
