"""Compare the force stencil after splitting a shell at the same initial time and duration."""
from itertools import pairwise
import math
from pathlib import Path
import sys
import tomllib

from check_ion_clock import save
from check_ion_dynamics import FOUR, G, halo_mass, shell_volume
from check_ion_mesh import BAND, CASES, HARMONIC, check
from check_ion_radhydro import EPS, table

CASES_IN_ORDER = {**CASES, **HARMONIC}


def forces(root, name, halo, dt):
    folder = root / "step-1"
    faces = table(folder, "faces")
    start, end = table(folder, "start"), table(folder, "gas")
    radii = [0.] + [f["r0"] for f in faces]
    masses = [a["rho"] * shell_volume(x, y) for a, (x, y) in zip(start, pairwise(radii), strict=True)]
    parts = CASES_IN_ORDER[name][0]
    # Include each bounding face once and all the new faces between them.
    for j in range(BAND.start-1, BAND.start+parts*len(BAND)):
        f = faces[j-1]
        assert f["k"] == j and dt == f["dt"]
        left, right = start[j-1:j+1]
        x, y = f["r0"], f["r"]
        m = math.fsum(masses[:j])
        mu = .5 * (masses[j-1] + masses[j])
        g0 = G * (m + halo_mass(halo, x)) / x**2
        dp = left["pressure"] - right["pressure"]
        p0 = FOUR * x*x * dp / mu
        mid = .5 * (x+y)
        g = G * (m/x/y + halo_mass(halo, mid)/mid**2)
        area = FOUR / 3 * (x*x + x*y + y*y)
        pressure = area * (.5 * (left["pressure"] + end[j-1]["pressure"])
                           - .5 * (right["pressure"] + end[j]["pressure"])) / mu
        viscosity = (f["hi"] - faces[j]["lo"]) / mu
        net = (f["u"] - f["u0"]) / dt
        # The coupled solver normalizes the force residual by the gross
        # momentum scale. Its independent check runs first in check().
        yield dict(case=name, face=j, mass=m, radius=x, pressure0=p0, gravity0=-g0,
                   support=p0/g0, dt=dt, pressure=pressure, gravity=-g,
                   viscosity=viscosity, radiation=f["accel"], net=net,
                   error=math.fsum((pressure, -g, viscosity, f["accel"], -net)),
                   relative_net=net/g, velocity=f["u"], velocity0=f["u0"])


def variation(rows, field):
    return math.fsum(abs(a[field]-b[field]) for a,b in pairwise(rows))


def study(root, control, source, boundary, out):
    halo = tomllib.loads(boundary.read_text())["ext_halo"]
    summaries, faces, parents = [], [], {}
    dt = None
    for name, (parts, _, _) in CASES_IN_ORDER.items():
        run = root / name
        _, steps, _, _, rejected, target = check(run, name, control/"step-1", source, boundary)
        step, = steps
        if dt is None:
            dt = step["dt"]
        assert not rejected and (step["time"], step["time_lo"]) == (target, 0.) and dt == target
        grid = list(forces(run, name, halo, dt))
        original = grid[::parts]
        assert len(original) == len(BAND)+1
        parents[name] = original
        faces.extend(grid)
        row = dict(case=name, duration=dt, parts=parts, corrections=step["work"],
                   max_error=max(abs(r["error"]) for r in grid))
        for key in ("support", "relative_net"):
            row[key] = variation(grid, key)
            row[key+"_excess"] = row[key] - variation(original, key)
        summaries.append(row)
    paired = []
    for left, right in (("flat", "t2"), ("t2", "t4"), ("v2", "v4")):
        for k, (a, b) in enumerate(zip(parents[left], parents[right], strict=True), BAND.start-1):
            assert math.isclose(a["mass"], b["mass"], rel_tol=64*EPS)
            assert a["radius"] == b["radius"] and a["velocity0"] == b["velocity0"]
            paired.append(dict(left=left, right=right, parent_face=k, mass=b["mass"],
                               support=a["support"]-b["support"], net=a["net"]-b["net"],
                               velocity=a["velocity"]-b["velocity"]))
    out.mkdir()
    for file, series in (("summary", summaries), ("faces", faces), ("matched", paired)):
        save(out/(file+".csv"), series)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 6:
        raise SystemExit("Expected FIRST_STEPS CONTROL SOURCE BOUNDARY NEW_OUT")
    study(*map(Path, sys.argv[1:]))
