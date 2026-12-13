"""Compare the z=19 number density and enclosed mass in ABN02 Fig. 2.

This input sensitivity check does not change the gas profiles used by Titan.
"""
import argparse
import csv
import hashlib
import json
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


def samples(path,name):
    with path.open() as f:
        rows = csv.DictReader(line for line in f if not line.startswith("#"))
        return sorted((float(r["x"]),float(r["y"])) for r in rows if r["curve"]==name)


def audit(path):
    density, mass = samples(path,"n_r"), samples(path,"M_r")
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


def particles_in_shell(lo,hi,profile):
    """Integrate panel A between arbitrary faces, splitting at every knot."""
    if not 0 <= lo < hi <= profile[-1][0]:
        raise ValueError("Shell outside density profile")
    first,n = profile[0]
    pieces = []
    if lo < first:
        a = min(hi,first)
        pieces.append(4*math.pi/3*n*(a-lo)*(a*a+a*lo+lo*lo))
    for (r0,n0),(r1,n1) in zip(profile,profile[1:]):
        a,b = max(lo,r0),min(hi,r1)
        if a < b:
            slope = math.log(n1/n0)/math.log(r1/r0)
            pieces.append(shell_particles(a,b,n0*(a/r0)**slope,n0*(b/r0)**slope))
    return math.fsum(pieces)


def source_profile(root, *, red=False):
    source = "data/abn02_red_fig2.csv" if red else "data/abn02_z19_fig2.csv"
    path = root/"source"/source
    provenance = json.loads((root/"provenance.json").read_text())
    problem = "eulerian" if red else "z19"
    if provenance["args"][:2] != ["run",problem]:
        raise ValueError(f"Expected a fresh {problem} run")
    if hashlib.sha256(path.read_bytes()).hexdigest()!=provenance["files"][source]:
        raise ValueError("Changed ABN02 data")
    return path


def mesh_audit(root, *, red=False):
    from compare_cloud_forces import snapshot
    from compare_cloud_states import shell_volume
    path = source_profile(root,red=red)
    snap = snapshot(root,0)
    state = snap.state
    profile = [(10**x*PC_CM,10**y) for x,y in samples(path,"n_r")]
    if state["r"][0]!=0 or not all(a[0]<b[0] for a,b in zip(profile,profile[1:])):
        raise ValueError("Expected regular centre and increasing sample radii")
    mass = []
    previous = None
    for k,rho in enumerate(state["rho"]):
        a,b = state["r"][k:k+2]
        particles = particles_in_shell(a,b,profile)
        mass.append(particles*PARTICLE_G)
        density = mass[-1]/shell_volume(a,b)
        yield dict(shell=k+1,inner_pc=a/PC_CM,outer_pc=b/PC_CM,
                   initial_rho=rho,panel_a_rho=density,
                   initial_over_previous=rho/state["rho"][k-1] if k else None,
                   panel_a_over_previous=density/previous if previous is not None else None,
                   initial_enclosed_solar=state["m"][k+1]/M_SUN,
                   panel_a_enclosed_solar=math.fsum(mass)/M_SUN)
        previous = density


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh",type=Path,help="Compare shell means on the initial mesh of an ABN02 run")
    parser.add_argument("--red",action="store_true",help="Use the red dotted gas profile with --mesh")
    args = parser.parse_args()
    if args.red and not args.mesh:
        parser.error("--red requires --mesh")
    rows = list(mesh_audit(args.mesh,red=args.red) if args.mesh else
                audit(Path(__file__).resolve().parents[1]/"data/abn02_z19_fig2.csv"))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
