"""Separate the instantaneous central H2 fraction sources on a fixed grid.

python3 -B scripts/cloud_central_h2.py RUN REPLAY/convection.csv > central.csv
Replay the desired steps with cloud_convection.jl first. No stage integration.
"""
import csv
import math
from pathlib import Path
import sys
import tomllib

from compare_cloud_states import read, shell_volume


def first_face(values, r, u):
    """Upwind at the first interior face with the van Leer harmonic slope."""
    if u >= 0:
        return values[0]  # No inner neighbour for the first shell.
    a, b, c = values[:3]
    left = (b-a) / ((r[2]-r[0])/2)
    right = (c-b) / ((r[3]-r[1])/2)
    if not (left > 0 and right > 0 or left < 0 and right < 0):
        return b
    # Harmonic mean evaluated relative to the smaller slope.
    small, large = sorted((left, right), key=abs)
    return b - small * ((r[2]-r[1]) / (1 + small/large))


def terms(state, row):
    r, rho, x = state["r"], state["rho"], state["x_chem_2"]
    if len(rho) < 3 or r[0] != 0 or not all(a < b for a,b in zip(r[:3],r[1:4])):
        raise ValueError("Expected a regular centre and at least three shells")
    for key, value in (("r_outer_cm", r[1]), ("rho", rho[0]), ("T_K", state["T"][0])):
        if float(row[key]) != value:
            raise ValueError(f"Replay mismatch in {key}")
    u = state["u"][1]
    area = 4*math.pi*r[1]*r[1]
    mass = shell_volume(r[0],r[1])*rho[0]
    if mass <= 0 or mass != float(row["dm_g"]):
        raise ValueError("Inconsistent central shell mass")
    mdot = area*u*first_face(rho,r,u)
    xf = first_face(x,r,u)
    # d(mx)/dt - x dm/dt removes dilution due to the changing cell mass.
    adv = -mdot*(xf-x[0])/mass
    mix = float(row["mix_dxH2_s"])
    chem = float(row["chemical_dxH2_s"])
    if not all(map(math.isfinite,(adv,mix,chem))) or -float(row["h2_tracer_g_s"])/mass != mix:
        raise ValueError("Invalid H2 rate or mixing flux")
    return dict(xH2=x[0], face_xH2=xf, outward_g_s=mdot, advection_s=adv,
                mixing_s=mix, chemistry_s=chem, total_s=math.fsum((adv,mix,chem)))


def history(root, rows):
    mesh = tomllib.loads((root/"config.toml").read_text())["mesh"]
    if mesh["mode"]!="eulerian" or mesh["geometry"]!="spherical" or not mesh["regular_centre"]:
        raise ValueError("Expected a regular fixed spherical grid")
    last, grid, config = -1, None, None
    for row in rows:
        if row["zone"]!="1":
            continue
        step = int(row["step"])
        cfg, time, state = read(root/"ck"/f"ck_{step:09d}.h5")
        if step <= last or time != float(row["time_s"]) or (grid is not None and
                (grid != state["r"] or cfg != config)):
            raise ValueError("Inconsistent replay steps, configuration or grid")
        yield dict(step=step, time_s=time, **terms(state,row))
        last, grid, config = step, state["r"], cfg
    if last < 0:
        raise ValueError("Missing central samples")


if __name__ == "__main__":
    with open(sys.argv[2]) as f:
        samples = list(history(Path(sys.argv[1]),csv.DictReader(f)))
    writer = csv.DictWriter(sys.stdout,fieldnames=samples[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(samples)
