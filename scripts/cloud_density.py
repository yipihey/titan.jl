"""Bracket the first saved peak-density crossings on the same cloud grid.

python3 -B scripts/cloud_density.py RUN [TRIAL ...] --shell 65 --density 1e-16 1e-15
Supply strictly increasing targets in g cm^-3, or use --steps with one
saved step per run at exactly the same time. For one run, --window
FIRST LAST audits every step including both endpoints. Requires h5dump. Use
--vary-diffusion to change only convection.alpha_t or --refine-time
to decrease solver.dterr_rtol alone.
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
from cloud_prefix import clock, valid_advance
from compare_cloud_forces import gravity_mismatches, snapshot, through_radius
from compare_cloud_states import check_control
from force_window import G, saved_frames


def stored_log(rho):
    return struct.unpack("<f", struct.pack("<f", math.log10(rho)))[0]


def crossings(frames, targets, exact, *, field="logrho", select=max):
    """Bracket first crossings. Float32 logs exclude candidates, checkpoints confirm."""
    if not targets or any(not 0 < x < math.inf for x in targets) or any(
            a >= b for a, b in zip(targets, targets[1:])):
        raise ValueError("Expected positive, finite, increasing targets")
    previous = (-math.inf,0.)
    index = 0
    for expected, (step, time, fields) in enumerate(frames):
        profile = fields[field]
        if not isinstance(time,tuple):
            time = (time,0.)
        if (step != expected or not previous < time or not all(map(math.isfinite,time))
                or time[0]+time[1]!=time[0]
                or not profile or not all(map(math.isfinite, profile))):
            raise ValueError("Expected complete ordered profiles from step zero")
        previous = time
        if select(profile) < stored_log(targets[index]):
            continue
        value = exact(step)
        while value >= targets[index]:
            if step == 0 or exact(step-1) >= targets[index]:
                raise ValueError(f"No lower bracket for {field} crossing")
            yield targets[index], step
            index += 1
            if index == len(targets):
                return
    raise ValueError(f"No crossing recorded for {targets[index]}")


def bracket_duration(root, step, start, stop, start_lo=0., stop_lo=0.):
    """Use the accepted dt at the upper bracket even below one absolute clock tick."""
    k, time, dt = clock(root / "ck" / f"ck_{step:09d}.h5")
    advance = (valid_advance((start,start_lo),(stop,stop_lo),dt) if start_lo or stop_lo
               else start < stop and start+dt == stop)
    if k != step or not advance or time != stop or not math.isfinite(stop) or not 0 < dt < math.inf:
        raise ValueError(f"Inconsistent crossing clock at step {step}")
    return dt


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


def compare(roots, targets, shell, vary_diffusion, *, refine_time=False, steps=None, window=None):
    if steps is not None and (len(steps)!=len(roots) or any(i<0 for i in steps)):
        raise ValueError("Select one nonnegative step per run")
    if sum(x is not None for x in (targets,steps,window)) != 1 or (vary_diffusion and refine_time):
        raise ValueError("Choose one comparison and at most one control")
    if window is not None and (len(roots)!=1 or refine_time or vary_diffusion
                               or not 0 <= window[0] <= window[1]):
        raise ValueError("Expected an ordered window on one run")
    first = roots[0]
    boundary = (first/"boundary.toml").read_bytes()
    halo = tomllib.loads(boundary.decode()).get("ext_halo")
    reference = snapshot(first, 0)
    rows = []
    times = []
    varied = False
    for index,root in enumerate(roots):
        if (root/"boundary.toml").read_bytes() != boundary:
            raise ValueError("Different boundary data")

        @lru_cache(maxsize=2)
        def get(step):
            nonlocal varied
            snap = snapshot(root, step)
            if snap.initial != reference.initial:
                raise ValueError("Different initial states")
            if index and refine_time:
                check_control(reference.config, snap.config)
            elif index and vary_diffusion and snap.config != reference.config:
                # A set can include same-input solver revisions alongside
                # the lower-diffusion run. Verify each changed control.
                check_control(reference.config, snap.config, diffusion=True)
                varied = True
            elif snap.config != reference.config:
                raise ValueError("Different controls")
            return snap

        stop = tomllib.loads((root/"latest.toml").read_text())["step"]
        if window is not None or steps is not None:
            start, end = window if window is not None else (steps[index],)*2
            if end > stop:
                raise ValueError("Step not published")
            for i in range(start, end+1):
                snap = get(i)
                time = snap.time,snap.time_lo
                if steps is not None and times and time != times[0]:
                    raise ValueError("Unequal elapsed times")
                if window is not None and times and not time > times[-1]:
                    raise ValueError("Non-increasing checkpoint clock")
                times.append(time)
                rows.append(dict(run=root.name, **sample(i,snap,shell,halo)))
            continue
        frames = saved_frames(root, 0, stop, precise=True)
        for target, step in crossings(frames, targets, lambda i: max(get(i).state["rho"])):
            before, after = get(step-1), get(step)
            dt = bracket_duration(root,step,before.time,after.time,before.time_lo,after.time_lo)
            tff = math.sqrt(3*math.pi/(32*G*target))
            for i, snap in ((step-1, before), (step, after)):
                times.append((snap.time,snap.time_lo))
                rows.append(dict(run=root.name, target_g_cm3=target, dt_s=dt,
                                 dt_over_tff=dt/tff, **sample(i, snap, shell, halo)))
    if vary_diffusion and not varied:
        raise ValueError("Expected at least one change in convection.alpha_t")
    if any(lo for _,lo in times):
        for row,(_,lo) in zip(rows,times,strict=True):
            row["time_lo_s"] = lo
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path, nargs="+")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--density", type=float, nargs="+")
    mode.add_argument("--steps", type=int, nargs="+")
    mode.add_argument("--window", type=int, nargs=2, metavar=("FIRST","LAST"))
    parser.add_argument("--shell", type=int, required=True)
    control = parser.add_mutually_exclusive_group()
    control.add_argument("--vary-diffusion", action="store_true")
    control.add_argument("--refine-time", action="store_true")
    args = parser.parse_args()
    rows = compare(args.runs, args.density, args.shell, args.vary_diffusion,
                   refine_time=args.refine_time,steps=args.steps,window=args.window)
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
