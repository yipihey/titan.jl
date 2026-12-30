"""Instantaneous self-gravity power audit on saved Eulerian profiles, cgs."""
import csv
import math
import sys
from pathlib import Path

from compare import rows
from profiles import checkpoint, RSUN

G = 6.67430e-8


def graded_face(q, r, rc, velocity, j):
    """Titan MeshMotion.graded_face on zero-based cell and face arrays."""
    direction = 1 if velocity >= 0 else -1
    k = j-1 if direction == 1 else j
    if k in (0, len(q)-1):
        return q[k]
    d, u = k+direction, k-direction
    a = (q[k]-q[u])/(rc[k]-rc[u])
    b = (q[d]-q[k])/(rc[d]-rc[k])
    if not ((a > 0 and b > 0) or (a < 0 and b < 0)):
        return q[k]
    x, y = r[j]-rc[k], rc[d]-r[j]
    if abs(a) <= abs(b):
        x *= a/b
    else:
        y *= b/a
    delta = q[d]-q[k]
    if abs(x) <= abs(y):
        return q[k]+delta*(x/(x+y))
    return q[d]-delta*(y/(x+y))


def audit(m, r, u, rho, faces):
    """Restrict mass transport to selected faces for a closed derivative check."""
    rc = [(a+b)/2 for a, b in zip(r, r[1:])]
    dm = [4*math.pi/3*(b**3-a**3)*d for a, b, d in zip(r, r[1:], rho)]
    phi = [0.] + [-G*mass/radius for mass, radius in zip(m[1:], r[1:])]
    flux = [0.]*len(r)
    work, transport = [], []
    for j in faces:
        mass = (dm[j-1]+dm[j])/2
        flux[j] = 4*math.pi*r[j]**2*u[j]*graded_face(rho, r, rc, u[j], j)
        jump = (phi[j+1]-phi[j-1])/2 + G*mass/r[j]
        transport.append(flux[j]*jump)
        work.append(-mass*u[j]*G*m[j]/r[j]**2)

    # Differentiate U=sum(dm[k]*(phi[k]+phi[k+1])/2) directly.
    # Continuity gives d(enclosed mass)/dt = -flux at fixed radii.
    dphi = [0.] + [G*f/radius for f, radius in zip(flux[1:], r[1:])]
    rate = math.fsum(((flux[k]-flux[k+1])*(phi[k]+phi[k+1]) +
                      d*(dphi[k]+dphi[k+1]))/2 for k, d in enumerate(dm))
    scale = math.fsum(map(abs, transport))
    if abs(rate-math.fsum(transport)) > 1e-11*scale:
        raise ValueError("binding-energy derivative mismatch")
    gap = [a+b for a,b in zip(transport, work)]
    return (math.fsum(work), rate, math.fsum(gap), math.fsum(map(abs, gap)))


def evaluate(row, coarse, fine):
    nz, step = int(row["nz"]), int(row["step"])
    path, data = checkpoint(coarse if nz == 100 else fine, step, nz, ("m", "r", "u", "rho"))
    m, r, u, rho = data
    peak = min(range(nz+1), key=u.__getitem__)
    if not math.isclose(r[peak]/RSUN, float(row["R_peak"]), rel_tol=1e-8):
        raise ValueError(f"peak mismatch in {path}")
    for label, lo, hi in (("inner", 0, .5), ("transition", .5, 1), ("outer", 1, 2)):
        faces = [j for j in range(1,nz) if lo*r[peak] < r[j] <= hi*r[peak]]
        work, rate, gap, absolute = audit(*data, faces)
        yield [row["anchor"], nz, step, label, len(faces), work, rate, gap, absolute]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("anchor nz step region faces force_power binding_rate gap abs_gap".split())
    roots = list(map(Path, sys.argv[1:]))
    for row in rows(Path(__file__).with_name("contraction.csv")):
        if row["match"] != "density":
            writer.writerows(evaluate(row, *roots))
