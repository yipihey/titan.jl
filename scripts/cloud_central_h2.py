"""Separate the instantaneous central H2 fraction sources on a fixed grid.

python3 -B scripts/cloud_central_h2.py RUN REPLAY/convection.csv > central.csv
python3 -B scripts/cloud_central_h2.py RUN --profiles FIRST LAST > central.csv
Use cloud_convection.jl for full precision or reconstruct from saved profiles
and Float64 checkpoints. Both modes give instantaneous endpoint rates.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_chemistry import measure
from compare_cloud_forces import snapshot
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


def central_geometry(state):
    r, rho = state["r"], state["rho"]
    if len(rho) < 3 or r[0] != 0 or not all(a < b for a,b in zip(r[:3],r[1:4])):
        raise ValueError("Expected a regular centre and at least three shells")
    mass = shell_volume(r[0],r[1])*rho[0]
    if not 0 < mass < math.inf:
        raise ValueError("Invalid central shell mass")
    return mass, 4*math.pi*r[1]*r[1]


def sources(state, mass, area, mix, chem):
    r, rho, x = state["r"], state["rho"], state["x_chem_2"]
    u = state["u"][1]
    mdot = area*u*first_face(rho,r,u)
    xf = first_face(x,r,u)
    # d(mx)/dt - x dm/dt removes dilution due to the changing cell mass.
    adv = -mdot*(xf-x[0])/mass
    if not all(map(math.isfinite,(adv,mix,chem))):
        raise ValueError("Invalid H2 rate")
    return dict(xH2=x[0], face_xH2=xf, outward_g_s=mdot, advection_s=adv,
                mixing_s=mix, chemistry_s=chem, total_s=math.fsum((adv,mix,chem)))


def terms(state, row):
    mass, area = central_geometry(state)
    for key, value in (("r_outer_cm", state["r"][1]), ("rho", state["rho"][0]),
                       ("T_K", state["T"][0]), ("dm_g", mass)):
        if float(row[key]) != value:
            raise ValueError(f"Replay mismatch in {key}")
    mix = float(row["mix_dxH2_s"])
    if -float(row["h2_tracer_g_s"])/mass != mix:
        raise ValueError("Inconsistent mixing flux")
    return sources(state,mass,area,mix,float(row["chemical_dxH2_s"]))


def profile_terms(state, mean_diffusion, net, nH):
    """Use exact neighbouring abundances, including near cancellation."""
    mass, area = central_geometry(state)
    if not (0 <= mean_diffusion < math.inf and 0 < nH < math.inf):
        raise ValueError("Invalid diffusivity or hydrogen density")
    # The regular centre has zero diffusivity. The saved zone average
    # is therefore half the coefficient on the first interior face.
    x, rho, r = state["x_chem_2"], state["rho"], state["r"]
    spacing = (r[2]+r[1])/2 - (r[1]+r[0])/2
    conductance = area*((rho[0]+rho[1])/2)*(2*mean_diffusion)/spacing
    mix = conductance*(x[1]-x[0])/mass
    chem = 2*net/nH
    result = sources(state,mass,area,mix,chem)
    # One Float32 epsilon on each published source covers rounding
    # plus the Float64 conversions. Include one subnormal spacing for D.
    scale = area*(rho[0]+rho[1])*abs(x[1]-x[0])/spacing/mass
    error = max(2**-149*scale,2**-23*abs(mix)) + 2**-23*abs(chem)
    return dict(**result,profile_error_s=error)


def profiles(root, first, last):
    if not 1 <= first <= last <= tomllib.loads((root/"latest.toml").read_text())["step"]:
        raise ValueError("Expected a committed interval of accepted steps")
    with (root/"solver.csv").open() as f:
        rows = {int(s["step"]):s for s in csv.DictReader(line for line in f if line.endswith("\n"))}
    for step in range(first,last+1):
        snap = snapshot(root,step)
        row = rows[step]
        if not snap.config["convection"]["enabled"] or snap.time != float(row["time_s"]):
            raise ValueError("Expected active convection and matching clocks")
        dt = float(row["dt_s"])
        local = measure(snap.frame,dict(step=step,t_s=snap.time,dt_s=dt),snap.state,0)
        rates = profile_terms(snap.state,snap.frame["cv_Dmix"][0],local["net"],local["nH_tot"])
        yield dict(step=step,time_s=snap.time,dt_s=dt,T_K=local["T_K"],rho=local["rho"],
                   dt_over_chem=local["dt_over_chem"],**rates)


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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("replay",nargs="?",type=Path)
    source.add_argument("--profiles",nargs=2,type=int,metavar=("FIRST","LAST"))
    args = parser.parse_args()
    if args.profiles:
        samples = list(profiles(args.root,*args.profiles))
    else:
        with args.replay.open() as f:
            samples = list(history(args.root,csv.DictReader(f)))
    writer = csv.DictWriter(sys.stdout,fieldnames=samples[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(samples)
