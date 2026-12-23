"""Compare fixed-face pressure and transport on native and paired shells."""
import csv
from collections import defaultdict
from itertools import pairwise
from math import fsum, pi
from pathlib import Path
import sys

from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume
from compare_line_profiles import write_table
from graded_drain import restrict
from graded_force_rate import inflow, rates
from audit_inner_density import X, M_H


def paired_pressure(r, mass, pressure, j):
    """Volume-average pressure on each side using only its three known jumps."""
    if j < 2 or j+2 > len(mass):
        raise ValueError("Need two shells on each side")
    def jump(k):
        return pressure[k-1] * (mass[k-1]+mass[k]) / (8*pi*r[k]**2)
    a,b,c,d,e = r[j-2:j+3]
    left = shell_volume(a,b)/shell_volume(a,c)
    right = shell_volume(d,e)/shell_volume(c,e)
    drop = fsum((left*jump(j-1),jump(j),right*jump(j+1)))
    return 8*pi*c**2 * drop / fsum(mass[j-2:j+2])


def project(root, n, row):
    s = snapshot(root, int(row["step"]))
    r = s.state["r"]
    if X * fsum(s.mass[:n]) / (M_H * shell_volume(0,r[n])) != row["nH"]:
        raise ValueError("Inconsistent central density")
    z = restrict(s.state,n,n//2,parents=10)
    for face in range(1,9):
        j = face*n
        native = rates(s,j)
        p = paired_pressure(r,s.mass,s.frame["mom_pressure"],j)
        # Linearity lets us project a hypothetical balancing pressure drop
        # without constructing an absolute pressure or changing the EOS.
        balance = -paired_pressure(r,s.mass,s.frame["mom_gravity"],j)
        mdot,pdot = inflow(z["r"],z["u"],z["rho"],j//2)
        transport = 2*(pdot-native["u"]*mdot)/fsum(s.mass[j-2:j+2])
        yield dict(radius=r[j], gravity=native["gravity"], paired_balance=balance,
                   pressure=native["pressure"], paired_pressure=p,
                   transport=native["advection"]+native["correction"], paired_transport=transport)


def bracket(series, target):
    (a,b), = [(x,y) for x,y in pairwise(series) if x["nH"]<target<=y["nH"]]
    if b["step"] != a["step"]+1:
        raise ValueError("Nonconsecutive samples")
    return a,b,(target-a["nH"])/(b["nH"]-a["nH"])


def compare(roots, path):
    series = defaultdict(list)
    with path.open() as stream:
        for row in csv.DictReader(stream):
            series[int(row["nz"]),int(row["face"])].append({k:float(v) for k,v in row.items()})
    for target in (1e22,1.4e22,2e22):
        for root,(n,nz,parent) in zip(roots,((2,137,101),(4,209,137)),strict=True):
            a,b,w = bracket(series[nz,1],target)
            for face,(l,h) in enumerate(zip(project(root,n,a),project(root,n,b),strict=True),1):
                x,y,t = bracket(series[parent,face],target)
                if not l["radius"] == h["radius"] == x["r_cm"] == y["r_cm"]:
                    raise ValueError("Different face radii")
                def coarse(key):
                    return x[key]+t*(y[key]-x[key])
                yield dict(nH=target,nz=nz,face=face,coarse_gravity=coarse("gravity"),
                           coarse_pressure=coarse("pressure"),
                           coarse_transport=coarse("advection")+coarse("correction"),
                           **{k:l[k]+w*(h[k]-l[k]) for k in l})


if __name__ == "__main__":
    write_table(sys.stdout,list(compare(list(map(Path,sys.argv[1:3])),Path(sys.argv[3]))))
