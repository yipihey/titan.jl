"""Bracket the first saved peak-density crossings on the same cloud grid.

python3 -B scripts/cloud_density.py RUN [TRIAL ...] --shell 65 --density 1e-16 1e-15
Supply strictly increasing targets in g cm^-3. Requires h5dump. Use
--vary-diffusion to allow a change in convection.alpha_t alone.
"""
import argparse
import csv
from functools import lru_cache
import math
from pathlib import Path
import struct
import sys
import tomllib

from cloud_heat import powers
from compare_cloud_forces import gravity_mismatches, snapshot, through_radius
from compare_cloud_states import check_control
from force_window import G, saved_frames


def stored_log(rho):
    return struct.unpack("<f", struct.pack("<f", math.log10(rho)))[0]


def crossings(frames, targets, exact):
    """Scan in time order. Float32 log density can exclude, never confirm."""
    if not targets or any(not 0 < x < math.inf for x in targets) or any(
            a >= b for a, b in zip(targets, targets[1:])):
        raise ValueError("Expected positive, finite, increasing targets")
    previous = -math.inf
    index = 0
    for expected, (step, time, fields) in enumerate(frames):
        profile = fields["logrho"]
        if (step != expected or not previous < time < math.inf
                or not profile or not all(map(math.isfinite, profile))):
            raise ValueError("Expected complete ordered profiles from step zero")
        previous = time
        if max(profile) < stored_log(targets[index]):
            continue
        peak = exact(step)
        while peak >= targets[index]:
            if step == 0 or exact(step-1) >= targets[index]:
                raise ValueError("No lower bracket for density crossing")
            yield targets[index], step
            index += 1
            if index == len(targets):
                return
    raise ValueError(f"No crossing recorded for {targets[index]}")


def audit_gravity(snap, halo):
    """Test the force used by the solver and separately measure mass closure."""
    for face in gravity_mismatches(snap, halo, saved_mass=True):
        raise ValueError(f"Gravity mismatch using checkpoint mass at shell {face}")
    mismatch = list(gravity_mismatches(snap, halo, saved_mass=False))
    errors = []
    for i in range(1, len(snap.mass)):
        gas = math.fsum(snap.mass[:i])
        errors.append((snap.state["m"][i] - gas) / gas)
    largest = max(errors, key=abs)
    return dict(mass_rel=largest, mass_shell=errors.index(largest)+1,
                gravity_mismatch_count=len(mismatch),
                gravity_first_mismatch=mismatch[0] if mismatch else None)


def sample(step, snap, shell, halo):
    state = snap.state
    rho = state["rho"]
    k = rho.index(max(rho))
    force = through_radius(snap, shell)
    centre = powers(snap.frame, state, 1)
    return dict(step=step, time_s=snap.time, peak_g_cm3=rho[k], peak_shell=k+1,
                peak_outer_cm=state["r"][k+1], peak_T_K=state["T"][k],
                peak_xH2=state["x_chem_2"][k], centre_g_cm3=rho[0],
                centre_T_K=state["T"][0], centre_xH2=state["x_chem_2"][0],
                centre_conv_erg_s=centre["net_conv_erg_s"],
                centre_h2_loss_erg_s=centre["h2_loss_erg_s"],
                centre_conv_over_h2=centre["conv_over_h2"],
                shell=shell, radius_cm=state["r"][shell], pressure=force["pressure"],
                net=force["net"], u_outer_cm_s=force["u_outer_cm_s"],
                **audit_gravity(snap, halo))


def compare(roots, targets, shell, vary_diffusion):
    first = roots[0]
    boundary = (first/"boundary.toml").read_bytes()
    halo = tomllib.loads(boundary.decode()).get("ext_halo")
    reference = snapshot(first, 0)
    rows = []
    for root in roots:
        if (root/"boundary.toml").read_bytes() != boundary:
            raise ValueError("Different boundary data")

        @lru_cache(maxsize=2)
        def get(step):
            snap = snapshot(root, step)
            if snap.initial != reference.initial:
                raise ValueError("Different initial states")
            if snap.config != reference.config:
                if not vary_diffusion:
                    raise ValueError("Different controls")
                check_control(reference.config, snap.config, diffusion=True)
            return snap

        stop = tomllib.loads((root/"latest.toml").read_text())["step"]
        frames = saved_frames(root, 0, stop)
        for target, step in crossings(frames, targets, lambda i: max(get(i).state["rho"])):
            before, after = get(step-1), get(step)
            dt = after.time - before.time
            tff = math.sqrt(3*math.pi/(32*G*target))
            for i, snap in ((step-1, before), (step, after)):
                rows.append(dict(run=root.name, target_g_cm3=target, dt_s=dt,
                                 dt_over_tff=dt/tff, **sample(i, snap, shell, halo)))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    parser.add_argument("--density", type=float, nargs="+", required=True)
    parser.add_argument("--shell", type=int, required=True)
    parser.add_argument("--vary-diffusion", action="store_true")
    args = parser.parse_args()
    rows = compare(args.runs, args.density, args.shell, args.vary_diffusion)
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
