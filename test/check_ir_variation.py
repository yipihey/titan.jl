"""Compare the smooth-source results with the continuous projected disk."""
import csv
import math
from pathlib import Path
import sys


def sphere_power(rate):
    # At t=1 a complete chord with impact parameter b has radiance
    # exp(rate) (1-exp(-2*k*sqrt(1-b^2)))/k with k=chi+rate.
    # Integrate 2*pi*b db. At zero extinction the integral of the
    # chord length equals the volume of the emitting sphere.
    k = 1+rate
    if k==0:
        return math.exp(rate)*4*math.pi/3
    return math.exp(rate)*(math.pi/k)*(1-(1-(1+2*k)*math.exp(-2*k))/(2*k*k))


def check(path):
    methods = ("constant","shape","fit")
    rates,grids,counts = (-1,1),(8,16,32,64,128),(4,16,64)
    cases = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key = int(row["n"]),int(row["steps"]),int(float(row["rate"])),row["method"]
            if key in cases or float(row["rate"])!=key[2]:
                raise ValueError("Invalid smooth-source case")
            cases[key] = row
    expected = {(n,m,l,s) for n in grids for m in counts for l in rates for s in methods}
    if cases.keys()!=expected:
        raise ValueError("Incomplete comparison")

    for rate in rates:
        exact = sphere_power(rate)
        for method in methods:
            prev_quad = math.inf
            prev_joint = math.inf
            for n in grids:
                ref = float(cases[n,4,rate,"constant"]["exact_power"])
                quad = ref/exact-1
                if rate==-1:
                    # Weighted path lengths recover the volume up to
                    # rounding of the geometry and quadrature.
                    if abs(quad)>8*n*sys.float_info.epsilon:
                        raise ValueError("Incorrect transparent sphere volume")
                elif not 0<quad<prev_quad:
                    # Concavity in path length makes the annulus mean
                    # path overestimate the mean radiance at nonzero k.
                    raise ValueError("Disk quadrature failed under spatial refinement")
                prev_quad = quad
                for m in counts:
                    r = cases[n,m,rate,method]
                    p = float(r["power"])
                    if not (ref==float(r["exact_power"]) and 0<p<math.inf
                            and (p-ref)/ref==float(r["edge"])):
                        raise ValueError("Inconsistent angular reference")
                    if n!=2*m:
                        continue
                    err = float(r["energy_L1"])
                    if not 0<err<prev_joint:
                        raise ValueError("Shell energy failed to converge on joint refinement")
                    prev_joint = err
                    yield dict(rate=rate,method=method,n=n,steps=m,exact=exact,
                               quadrature=quad,discrete_edge=float(r["edge"]),
                               continuum_edge=p/exact-1,energy_L1=err)


if __name__=="__main__":
    rows = list(check(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
