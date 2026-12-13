"""Compare the z=19 number density and enclosed mass in ABN02 Fig. 2.

This input sensitivity check does not change the gas profiles used by Titan.
"""
import csv
import math
from pathlib import Path
import sys

PC_CM = 3.08567758149e18
M_SUN = 1.98847e33
M_H = 1.6735575e-24
# Nominal neutral primordial mean particle mass used in docs/verification/z19.md.
# The logarithmic density slope is independent of this constant conversion.
PARTICLE_G = 1.22 * M_H


def shell_particles(r0, r1, n0, n1, *, stop=None):
    """Integrate a power law in number density between two positive samples."""
    width = math.log(r1/r0)
    exponent = 3 + math.log(n1/n0)/width
    if stop is not None:
        if not r0 <= stop <= r1:
            raise ValueError("Integration endpoint outside the density interval")
        width = math.log(stop/r0)
    integral = math.expm1(exponent*width)/exponent if exponent else width
    return 4*math.pi*n0*r0**3*integral


def audit(path):
    with path.open() as f:
        samples = list(csv.DictReader(line for line in f if not line.startswith("#")))

    def curve(name):
        return sorted((float(r["x"]), float(r["y"])) for r in samples if r["curve"] == name)

    density, mass = curve("n_r"), curve("M_r")
    # Extend the innermost plotted density to zero radius. Include every
    # density knot in the integral, even if the mass curve lacks that knot.
    r0, n0 = (10**x for x in density[0])
    total = 4*math.pi/3 * (r0*PC_CM)**3 * n0
    counts = {density[0][0]: total}
    for x, y in density[1:]:
        r, n = 10**x, 10**y
        total += shell_particles(r0*PC_CM, r*PC_CM, n0, n)
        counts[x] = total
        r0, n0 = r, n

    plotted = dict(density)
    left = 3.0  # uniform unresolved core in the z=19 mass reconstruction
    for i, (x, y) in enumerate(mass):
        radius, enclosed = 10**x, 10**y
        from_density = counts[x]*PARTICLE_G/M_SUN
        # On M ∝ r^s, rho = (dM/dr)/(4π r²) = s M/(4π r³).
        unit = enclosed*M_SUN/(4*math.pi*(radius*PC_CM)**3)
        right = None
        if i+1 < len(mass):
            x1, y1 = mass[i+1]
            right = (y1-y)/(x1-x)
        yield dict(radius_pc=radius, mass_solar=enclosed, density_cm3=10**plotted[x],
                   integrated_solar=from_density, integrated_over_mass=from_density/enclosed,
                   slope_in=left, slope_out=right, rho_in=left*unit,
                   rho_out=None if right is None else right*unit)
        left = right


if __name__ == "__main__":
    rows = list(audit(Path(__file__).resolve().parents[1]/"data/abn02_z19_fig2.csv"))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
