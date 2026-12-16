"""Compare the force stencil after splitting a shell at the same initial time and duration."""
import argparse
from itertools import pairwise
import math
from pathlib import Path
import tomllib

from check_ion_clock import save
from check_ion_dynamics import FOUR, G, halo_mass, shell_volume
from check_ion_flow import material
from check_ion_mesh import BAND, CASES, GRIDS, HARMONIC, check, lw_alone
from check_ion_radhydro import EPS, table

CASES_IN_ORDER = {**CASES, **HARMONIC}


def forces(root, name, halo, dt):
    folder = root / "step-1"
    faces = table(folder, "faces")
    start, end = table(folder, "start"), table(folder, "gas")
    radii = [0.] + [f["r0"] for f in faces]
    masses = [a["rho"] * shell_volume(x, y) for a, (x, y) in zip(start, pairwise(radii), strict=True)]
    parts = GRIDS[name][0]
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


def jumps(run, name, faces):
    """Exact pressure split. P/(rho T) includes all nonideal EOS effects."""
    start=table(run/"step-1","start")
    for k,face in enumerate(faces,BAND.start-1):
        j=face["face"]
        a,b=start[j-1:j+1]
        dp,dr,dt=(math.log(a[key]/b[key]) for key in ("pressure","rho","T"))
        yield dict(case=name,parent_face=k,face=j,log_pressure=dp,log_density=dr,
                   log_temperature=dt,log_factor=math.fsum((dp,-dr,-dt)),
                   h2_left=material(a)["h2"],h2_right=material(b)["h2"])


def study(root, control, source, boundary, out, parabolic=False):
    halo = tomllib.loads(boundary.read_text())["ext_halo"]
    summaries, faces, parents = [], [], {}
    changes=[]
    dt = None
    cases=CASES_IN_ORDER
    pairs=[("flat","t2"),("t2","t4"),("v2","v4")]
    if parabolic:
        tags="tvpm"
        cases={tag+str(n):GRIDS[tag+str(n)] for tag in tags for n in (2,4,8)}
        pairs=[(tag+str(n),tag+str(2*n)) for tag in tags for n in (2,4)]
    for name, (parts, _, _) in cases.items():
        run = root / name
        _, steps, _, costs, rejected, target = check(run, name, control/"step-1", source, boundary)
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
        if parabolic:
            changes.extend(jumps(run,name,original))
            row.update(minimum=min(r["support"] for r in grid),
                       maximum=max(r["support"] for r in grid),
                       lw_alone=lw_alone(run,steps,costs))
        for key in ("support", "relative_net"):
            row[key] = variation(grid, key)
            row[key+"_excess"] = row[key] - variation(original, key)
        summaries.append(row)
    paired = []
    rms=[]
    for left, right in pairs:
        start=len(paired)
        for k, (a, b) in enumerate(zip(parents[left], parents[right], strict=True), BAND.start-1):
            assert math.isclose(a["mass"], b["mass"], rel_tol=64*EPS)
            assert a["radius"] == b["radius"] and a["velocity0"] == b["velocity0"]
            paired.append(dict(left=left, right=right, parent_face=k, mass=b["mass"],
                               support=a["support"]-b["support"], net=a["net"]-b["net"],
                               velocity=a["velocity"]-b["velocity"]))
        if parabolic:
            rows=paired[start:]
            rms.append(dict(left=left,right=right,faces=len(rows),
                **{key:math.sqrt(math.fsum(row[key]**2 for row in rows)/len(rows))
                   for key in ("support","net","velocity")}))
    out.mkdir()
    for file, series in (("summary", summaries), ("faces", faces), ("matched", paired)):
        save(out/(file+".csv"), series)
    if parabolic:
        save(out/"rms.csv",rms)
        save(out/"jumps.csv",changes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","control","source","boundary","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--parabolic",action="store_true",help="Compare all sloped methods on 2, 4 and 8 subdivisions")
    study(**vars(parser.parse_args()))
