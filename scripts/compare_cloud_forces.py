"""Compare signed accelerations in cm/s² on shared interior faces at equal times.

python3 -B scripts/compare_cloud_forces.py BASE STEP TRIAL STEP > forces.csv
Use --regions for force moments or --powers for convective and H₂
powers integrated through shared radii. Use --vary-diffusion to compare
only convection.alpha_t on the same grid and initial state.
Use --momentum to compare a positive flux_tie_hi with zero.
Requires h5dump and Python 3.11+. No temporal or spatial interpolation.
"""
import argparse
import csv
from itertools import pairwise
import math
from pathlib import Path
import struct
import sys
import tomllib
from typing import NamedTuple

from abn02_density import shell_particles
from cloud_heat import powers
from cloud_width import binding_drop
from compare_cloud_states import checkpoint_config, check_control, read, shell_volume
from force_window import G, TERMS, moment_ratios, saved_frames

R_SUN = 6.957e10  # cm, src/Constants.jl


def shared_faces(base, trial):
    for grid in (base, trial):
        if not grid or grid[0] != 0 or not all(b > a for a, b in zip(grid, grid[1:])):
            raise ValueError("Expected increasing radii from zero")
    index = {r: j for j, r in enumerate(trial)}
    if base[-1] != trial[-1] or not set(base).issubset(index):
        raise ValueError("Trial grid must contain all reference faces including the outer boundary")
    return [index[r] for r in base]


class Snapshot(NamedTuple):
    config: dict
    initial: dict
    time: float
    frame: dict
    mass: list
    state: dict
    time_lo: float = 0.


def snapshot(root, step, *, initial_root=None, anchor=(0,(0.,0.))):
    config = tomllib.loads((root / "config.toml").read_text())
    mesh = config["mesh"]
    if mesh["mode"] != "eulerian" or mesh["geometry"] != "spherical" or not mesh["regular_centre"]:
        raise ValueError("Expected a fixed spherical cloud")
    micro = config["microphysics"]
    # Skip the optional dataset only for a declared analytic run. Compare
    # the complete on-disk configuration with both checkpoints below.
    populations = micro.get("include_h2_ali") is not False or bool(micro.get("h2_tables_sha256"))
    # For a verified continuation use the original cloud for the grid test.
    origin = root if initial_root is None else initial_root
    # A pinned branch can start at a nonzero step and two-part epoch.
    first,expected = anchor
    if not 0<=first<=step:
        raise ValueError("Expected a snapshot at or after the anchor")
    cfg, t0, initial = read(origin / "ck" / f"ck_{first:09d}.h5",include_h2=populations,precise=True)
    current, (time,lo), state = read(root / "ck" / f"ck_{step:09d}.h5",include_h2=populations,precise=True)
    if checkpoint_config(cfg) != config or cfg != current or t0 != expected or initial["r"] != state["r"]:
        raise ValueError("Configuration or grid changed")
    (_, frame_time, frame), = saved_frames(root, step, step, precise=True)
    if not math.isfinite(time) or (time,lo) != frame_time:
        raise ValueError("Checkpoint and frame differ in time")
    if len(frame["logr_o"]) != len(state["rho"]):
        raise ValueError("Different profile and checkpoint dimensions")
    # Check that we are using the right saved profile, including
    # the outer-face convention and the H₂ species index.
    for field, values in (
        ("logr_o", (math.log10(r/R_SUN) for r in state["r"][1:])),
        ("u", (0.5*(left+right)/1e5 for left,right in pairwise(state["u"]))),
        ("logT", map(math.log10, state["T"])),
        ("logrho", map(math.log10, state["rho"])),
        ("xH2", state["x_chem_2"]),
    ):
        for value, stored in zip(values, frame[field], strict=True):
            if struct.pack("<f", value) != struct.pack("<f", stored):
                raise ValueError(f"Profile {field} differs from checkpoint")
    # Use the residual's dual mass, based on gas density times shell volume.
    mass = [rho*shell_volume(r,R) for rho,r,R in zip(
        state["rho"],state["r"][:-1],state["r"][1:],strict=True)]
    if not all(0 < x < math.inf for x in mass):
        raise ValueError("Nonpositive or nonfinite shell mass")
    return Snapshot(config, initial, time, frame, mass, state, lo)


def matched(base, first, trial, second, *, vary_diffusion=False, momentum=False):
    if (base / "boundary.toml").read_bytes() != (trial / "boundary.toml").read_bytes():
        raise ValueError("Unequal boundary data")
    x, y = snapshot(base, first), snapshot(trial, second)
    if (x.time,x.time_lo) != (y.time,y.time_lo):
        raise ValueError(f"Unequal elapsed times {(x.time,x.time_lo)} and {(y.time,y.time_lo)}")
    if vary_diffusion or momentum or x.config != y.config:
        check_control(x.config, y.config, diffusion=vary_diffusion, momentum=momentum)
        if x.initial != y.initial:
            raise ValueError("Changing one control requires the same initial state")
    indices = shared_faces(x.initial["r"], y.initial["r"])
    for key in ("m", "u"):
        if x.initial[key] != [y.initial[key][j] for j in indices]:
            raise ValueError(f"Different initial {key} at shared faces")
    return x, y, indices


def compare(base, first, trial, second, *, vary_diffusion=False, momentum=False):
    pair = matched(base, first, trial, second, vary_diffusion=vary_diffusion, momentum=momentum)
    yield from face_rows(pair,first,second)


def face_rows(pair,first,second):
    ref, alt, indices = pair
    initial,time,a,mass = ref.initial, ref.time, ref.frame, ref.mass
    b,trial_mass = alt.frame, alt.mass
    # Face i (zero-based) is the outer face of shell i (one-based).
    for i, j in enumerate(indices[1:-1], 1):
        row = dict(time_s=time, step=first, trial_step=second, shell=i, trial_shell=j,
                   radius_cm=initial["r"][i])
        for term in TERMS:
            x, y = a["mom_" + term][i-1], b["mom_" + term][j-1]
            if not math.isfinite(x) or not math.isfinite(y):
                raise ValueError(f"Unavailable {term} at shell {i}")
            row[term], row["trial_" + term] = x, y
        for prefix, k, m in (("", i, mass), ("trial_", j, trial_mass)):
            dual = (m[k-1] + m[k]) / 2
            if dual <= 0:
                raise ValueError("Nonpositive dual mass")
            row[prefix+"dual_g"] = dual
            # Positive when the total pressure decreases outwards.
            row[prefix+"dp_dyn_cm2"] = row[prefix+"pressure"] * dual / (4*math.pi*initial["r"][i]**2)
        yield row


def halo_mass(halo, radius):
    """Integrate the input density independently of the cached halo masses."""
    if halo is None:
        return 0.
    r, rho = halo["r_tab"], halo["rho_tab"]
    if len(r) != len(rho) or len(r) < 2 or not all(x > 0 for x in rho):
        raise ValueError("Expected a positive tabulated cloud halo")
    pieces = [rho[0]*shell_volume(0.,min(r[0],radius))]
    for k in range(len(r)-1):
        if radius <= r[k]:
            break
        pieces.append(shell_particles(r[k],r[k+1],rho[k],rho[k+1],
                                      stop=min(radius,r[k+1])))
    return math.fsum(pieces)


def gravity_mismatches(snap, halo, *, saved_mass):
    """Yield interior faces where predicted gravity differs after Float32 rounding."""
    if snap.config["hydro"]["gravity"] != "newtonian":
        raise ValueError("This gravity check requires Newtonian gravity")
    hydro = snap.config["hydro"]
    weight = hydro.get("gravity_weight","node")
    if weight not in ("node","shell"):
        raise ValueError("Unknown gravity weight")
    if weight == "shell" and not hydro.get("compatible_gravity_work"):
        raise ValueError("Shell gravity requires compatible work")
    radii = snap.state["r"]
    for i, r in enumerate(radii[1:-1], 1):
        gas = snap.state["m"][i] if saved_mass else math.fsum(snap.mass[:i])
        if weight == "shell":
            # Independent v1 pressure drop divided by the momentum
            # row's dual mass per area.
            rho = snap.state["rho"]
            drop = binding_drop(radii[i-1],r,radii[i+1],rho[i-1],rho[i],gas)
            dual = (snap.mass[i-1]+snap.mass[i])/2
            g = -4*math.pi*r*r*drop/dual - G*halo_mass(halo,r)/(r*r)
        else:
            g = -G*(gas+halo_mass(halo,r))/(r*r)
        if struct.pack("<f",g) != struct.pack("<f",snap.frame["mom_gravity"][i-1]):
            yield i


def check_gravity(snap, halo):
    """Check all unconstrained faces against density-integrated gas plus halo gravity."""
    for i in gravity_mismatches(snap, halo, saved_mass=False):
        raise ValueError(f"Gravity mismatch at shell {i}")


def moment_weights(snap,n):
    """Radius times the portion of each dual mass inside the aperture."""
    if not 1 <= n < len(snap.mass):
        raise ValueError("Region must end at an interior face")
    m = snap.mass[:n]
    # The contribution at the centre is zero. At the final face only
    # the inner half of the dual cell belongs to the selected region.
    return [r*(a+b)/2 for r,a,b in zip(
        snap.state["r"][1:n+1], m, m[1:]+[0.], strict=True)]


def through_radius(snap, n):
    """Integrate full shells 1..n with half their mass at each face."""
    weights = moment_weights(snap,n)
    m = snap.mass[:n]
    gravity, ratios = moment_ratios(snap.frame, weights)
    # The pressure force is 4π r² ΔP. Summing r times that force
    # telescopes to 3 V (volume-mean P minus surface P). Split the
    # last term to show the dependence on the adjacent outer shell.
    boundary = weights[-1]*snap.frame["mom_pressure"][n-1]
    interior = math.fsum(w*a for w,a in zip(weights[:-1],snap.frame["mom_pressure"]))
    contrast = (interior+boundary)/(4*math.pi*snap.state["r"][n]**3)
    gas = math.fsum(m)

    def average(key):
        return math.fsum(a*b for a,b in zip(m,snap.state[key][:n],strict=True))/gas
    return dict(mass_g=gas, T_mass_K=average("T"), xH2_mass=average("x_chem_2"),
                u_outer_cm_s=snap.state["u"][n], gravity_magnitude_erg=gravity,
                pressure_interior=interior/gravity, pressure_boundary=boundary/gravity,
                mean_minus_surface_dyn_cm2=contrast, **ratios)


def regions(base, first, trial, second, *, heat=False, vary_diffusion=False, momentum=False):
    pair = matched(base,first,trial,second,vary_diffusion=vary_diffusion, momentum=momentum)
    verify_gravity(base,pair)
    yield from region_rows(pair,first,second,heat=heat)


def verify_gravity(base,pair):
    x,y,_ = pair
    halo = tomllib.loads((base/"boundary.toml").read_text()).get("ext_halo")
    for snap in (x,y):
        check_gravity(snap,halo)


def region_rows(pair,first,second,*,heat=False):
    x,y,indices = pair
    # Power fluxes include the exterior boundary. An acceleration needs
    # two adjacent shells, so force moments end at the last interior face.
    for i,j in enumerate(indices[1:] if heat else indices[1:-1],1):
        row = dict(time_s=x.time, step=first, trial_step=second, shell=i,
                   trial_shell=j, radius_cm=x.state["r"][i])
        for prefix, snap, n in (("",x,i), ("trial_",y,j)):
            if heat:
                terms = powers(snap.frame,snap.state,n)
                row.update((prefix+k,v) for k,v in terms.items() if k != "shells")
                continue
            data = through_radius(snap,n)
            # The adjacent cell averages explain differences in the force
            # stencil at a shared radius. Radii bound the two-cell interval.
            for side, cell, edge in (("inner",n-1,n-1),("outer",n,n+1)):
                data[side+"_edge_cm"] = snap.state["r"][edge]
                data[side+"_rho"] = snap.state["rho"][cell]
                data[side+"_T_K"] = snap.state["T"][cell]
            row.update((prefix+k,v) for k,v in data.items())
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--regions",action="store_true")
    mode.add_argument("--powers",action="store_true")
    control = parser.add_mutually_exclusive_group()
    control.add_argument("--vary-diffusion",action="store_true")
    control.add_argument("--momentum",action="store_true")
    parser.add_argument("base",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("trial",type=Path)
    parser.add_argument("second",type=int)
    args = parser.parse_args()
    inputs = args.base,args.first,args.trial,args.second
    if args.regions or args.powers:
        rows = list(regions(*inputs,heat=args.powers,vary_diffusion=args.vary_diffusion,momentum=args.momentum))
    else:
        rows = list(compare(*inputs,vary_diffusion=args.vary_diffusion,momentum=args.momentum))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
