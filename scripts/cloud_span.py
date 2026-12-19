"""Test local convection gradients against the resolved initial ABN02 profiles."""
from bisect import bisect_right
import csv
import math
from pathlib import Path
import sys


def interpolate(radii, values, r, coord):
    """Linear in r or ln r inside a pair of zone centres. No extrapolation."""
    j = bisect_right(radii, r)
    if r == radii[-1]:
        return values[-1]
    if not 0 < j < len(radii):
        raise ValueError("Displacement outside resolved profile")
    x0, x1 = coord(radii[j-1]), coord(radii[j])
    return values[j-1] + (values[j]-values[j-1])*(coord(r)-x0)/(x1-x0)


def spans(radii, values, face, r, distance, coord):
    """Each difference is oriented towards increasing radius."""
    def at(x):
        return interpolate(radii, values, x, coord)

    i = face-1
    if not (radii[i] < r < radii[i+1] and distance > 0):
        raise ValueError("Bad face or span")
    local = (values[i+1]-values[i])*distance/(radii[i+1]-radii[i])
    return dict(local=local, inner=at(r)-at(r-distance),
                outer=at(r+distance)-at(r),
                centred=at(r+distance/2)-at(r-distance/2))


def sample(base):
    with (base / "drivers/detachment/evolution/faces.csv").open() as file:
        first, = (q for q in csv.DictReader(file) if q["step"]=="1" and q["zone"]=="83")
    ratio = float(first["ell"])/(2*float(first["r_cm"]))
    for grid, face in (("log", 83), ("smooth", 82)):
        with (base / "initial/pressure" / (grid+".csv")).open() as file:
            rows = list(csv.DictReader(file))
        edges = [0.] + [float(q["r_pc"]) for q in rows]
        if any(int(q["shell"])!=i or not edges[i]>edges[i-1]
               for i,q in enumerate(rows,1)):
            raise ValueError("Invalid shell order")
        radii = [(a+b)/2 for a,b in zip(edges,edges[1:])]
        r = edges[face]
        if grid=="log" and not math.isclose(r*3.08567758149e18, float(first["r_cm"]),
                                             rel_tol=4*math.ulp(1.)):
            raise ValueError("Mismatched reference face")
        for profile, density, pressure in (("original","rho","p"), ("fit","fit_rho","p_fit")):
            for control, inv_gamma in (("gas",0.6), ("uniform_pressure",0.)):
                # Normalize before taking logs to avoid subtracting large offsets.
                ref = rows[face-1]
                vals = [math.log(float(q[density])/float(ref[density])) -
                        inv_gamma*math.log(float(q[pressure])/float(ref[pressure]))
                        for q in rows]
                for coord, transform in (("r",float), ("logr",math.log)):
                    for fraction in (1/8,1/4,1/2,1.):
                        distance = r*ratio*fraction
                        yield dict(grid=grid,face=face,r_pc=r,profile=profile,control=control,
                                   coord=coord,fraction=fraction,length_pc=distance,
                                   **spans(radii,vals,face,r,distance,transform))


if __name__ == "__main__":
    for i,row in enumerate(sample(Path(sys.argv[1]))):
        if not i:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
