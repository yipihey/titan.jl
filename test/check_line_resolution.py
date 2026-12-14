"""Compare H₂ angular and frequency refinements against the accepted luminosity."""
from collections import defaultdict
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def compare(folder,stages):
    endpoints = {int(r["step"]):float(r["escaped_erg_s"])
                 for r in rows(stages) if r["stage"]=="endpoint"}
    profiles = defaultdict(list)
    def key(r):
        return tuple(int(r[k]) for k in ("step","angle","sampling"))
    for r in rows(folder/"profile.csv"):
        profiles[key(r)].append(r)
    groups = defaultdict(dict)
    for r in rows(folder/"refinement.csv"):
        k,a,s = key(r)
        p = profiles.pop((k,a,s))
        if len(p)*a!=int(r["rays"]) or [int(x["zone"]) for x in p]!=list(range(1,len(p)+1)):
            raise ValueError("Incomplete radial grid")
        mesh = [(x["r_cm"],x["volume_cm3"]) for x in p]
        loss = [float(x["loss_erg_s"]) for x in p]
        lum = [0.,*(float(x["out_erg_s"]) for x in p)]
        if float(r["escape"])!=lum[-1] or not all(map(math.isfinite,loss+lum)):
            raise ValueError("Invalid escaping power")
        # Recompute the divergence error with compensated summation.
        # Ordinary summation of each positive norm can incur n roundoffs.
        scale = math.fsum(map(abs,loss))
        err = math.fsum(abs(x-(b-c)) for x,b,c in zip(loss,lum[1:],lum[:-1],strict=True))
        if not math.isclose(err/scale,float(r["closure_l1"]),rel_tol=2*len(p)*sys.float_info.epsilon):
            raise ValueError("Inconsistent luminosity divergence")
        groups[k][a,s] = mesh,loss,lum[-1]
    if profiles or not groups:
        raise ValueError("Unmatched profiles")
    for k,g in groups.items():
        if set(g)!={(1,2),(1,4),(2,2),(2,4),(4,8)} or g[1,2][2]!=endpoints[k]:
            raise ValueError("Missing quadrature or inconsistent reference")
        mesh,_,escape = g[1,2]
        if any(m!=mesh for m,_,_ in g.values()):
            raise ValueError("Grid changed")
        def change(start,end):
            x,y = g[start][1],g[end][1]
            return math.fsum(abs(i-j) for i,j in zip(x,y,strict=True))/math.fsum(map(abs,x))
        yield dict(step=k,frequency=change((1,2),(1,4)),angle=change((1,2),(2,2)),
                   base_to_fine=change((1,2),(4,8)),medium_to_fine=change((2,4),(4,8)),
                   escape_change=(g[4,8][2]-escape)/escape)


if __name__=="__main__":
    result = list(compare(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
