"""Static spherical transfer for piecewise constant shell coefficients."""
from bisect import bisect_right
import csv
from math import expm1, fsum, isfinite, pi, sqrt
from pathlib import Path
import sys


def moments(shells, zone, incident, divisions):
    """Return J and H at the outer boundary of a one-based zone."""
    radii = [r for r, _, _ in shells]
    if not (1 <= zone <= len(shells) and divisions >= 0 and
            all(r > a for a, r in zip([0.]+radii, radii)) and
            all(row[1] >= 0 and all(map(isfinite, row)) for row in shells)):
        raise ValueError("Invalid shell geometry or coefficients")
    R = radii[zone-1]

    def ray(impact):
        first = bisect_right(radii, impact)
        far = []
        z = 0.
        prev = impact
        for k in range(first, len(shells)):
            r, chi, source = shells[k]
            next_z = sqrt((r-impact)*(r+impact))
            length = (r-prev)*(r+prev)/(next_z+z)
            far.append((source, -expm1(-chi*length)))
            prev, z = r, next_z
        intensity = incident
        for source, weight in reversed(far[zone-first:]):
            intensity += (source-intensity)*weight
        inward = intensity
        inner = far[:zone-first]
        for source, weight in reversed(inner):
            intensity += (source-intensity)*weight
        for source, weight in inner:
            intensity += (source-intensity)*weight
        return intensity+inward, intensity-inward

    if divisions == 0:
        # Same face and midpoint tangencies as Titan. Integrate a
        # piecewise linear intensity exactly over each angular interval.
        nodes = [0.]
        for r in radii[:zone]:
            nodes.extend([(nodes[-1]+r)/2, r])
        j = h = 0.
        a = 0.
        ja, da = ray(R)
        for p in reversed(nodes[:-1]):
            b = sqrt((R-p)*(R+p))/R
            jb, db = ray(p)
            j += (b-a)*(ja+jb)/4
            h += (b-a)*((2*a+b)*da+(a+2*b)*db)/12
            a, ja, da = b, jb, db
        return j,h

    # Split at every tangent. The squared coordinate resolves the
    # square-root opening of a new chord at the low end of each interval.
    bounds = [sqrt((R-r)*(R+r))/R for r in reversed(radii[:zone])] + [1.]
    js, hs = [], []
    for a, b in zip(bounds, bounds[1:]):
        if b <= a:
            continue
        for i in range(divisions):
            for node in (-1/sqrt(3), 1/sqrt(3)):
                x = (i+0.5*(1+node))/divisions
                mu = min(1., a+(b-a)*x*x)
                j, diff = ray(R*sqrt((1-mu)*(1+mu)))
                weight = (b-a)*x/(2*divisions)
                js.append(weight*j)
                hs.append(weight*mu*diff)
    return fsum(js), fsum(hs)


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def compare(root):
    medium = {}
    for row in rows(root/"medium.csv"):
        shells = medium.setdefault(row["step"], [])
        if int(row["k"]) != len(shells)+1:
            raise ValueError("Shell sequence")
        shells.append(tuple(float(row[k]) for k in ("r","chi","S")))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["step","zone","divisions","h_static","h_vef","L_static","L_actual"])
    for face in rows(root/"faces.csv"):
        step, zone = face["step"], int(face["zone"])
        shells = medium.pop(step)
        bath = float(face["bath"])*2.99792458e10/(4*pi)
        for n in (0,1,2,4,8,16):
            j,h = moments(shells, zone, bath, n)
            power = (4*pi*shells[zone-1][0])**2*h/3.828e33
            writer.writerow([step,zone,n,h/j,face["h"],power,face["actual"]])
    if medium:
        raise ValueError("Unmatched states")


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
