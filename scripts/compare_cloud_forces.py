"""Compare signed accelerations in cm/s² on shared interior faces at equal times.

python3 -B scripts/compare_cloud_forces.py BASE STEP TRIAL STEP > forces.csv
Requires h5dump and Python 3.11+. No temporal or spatial interpolation.
"""
import csv
import math
from pathlib import Path
import struct
import sys
import tomllib

from compare_cloud_states import read
from force_window import TERMS, saved_frames

R_SUN = 6.957e10  # cm, src/Constants.jl


def shared_faces(base, trial):
    for grid in (base, trial):
        if not grid or grid[0] != 0 or not all(b > a for a, b in zip(grid, grid[1:])):
            raise ValueError("Expected increasing radii from zero")
    index = {r: j for j, r in enumerate(trial)}
    if base[-1] != trial[-1] or not set(base).issubset(index):
        raise ValueError("Trial grid must contain all reference faces including the outer boundary")
    return [index[r] for r in base]


def snapshot(root, step):
    config = tomllib.loads((root / "config.toml").read_text())
    mesh = config["mesh"]
    if mesh["mode"] != "eulerian" or mesh["geometry"] != "spherical" or not mesh["regular_centre"]:
        raise ValueError("Expected a fixed spherical cloud")
    cfg, t0, initial = read(root / "ck/ck_000000000.h5")
    current, time, state = read(root / "ck" / f"ck_{step:09d}.h5")
    if cfg != current or t0 != 0 or initial["r"] != state["r"]:
        raise ValueError("Configuration or grid changed")
    (_, frame_time, frame), = saved_frames(root, step, step)
    if not math.isfinite(time) or time != frame_time:
        raise ValueError("Checkpoint and frame differ in time")
    # One Float32 rounding, as in the explorer. Check the outer-face convention.
    for r, stored in zip(state["r"][1:], frame["logr_o"], strict=True):
        if struct.pack("<f", math.log10(r / R_SUN)) != struct.pack("<f", stored):
            raise ValueError("Profile radii differ from checkpoint")
    # Use the residual's dual mass, based on gas density times shell volume.
    mass = []
    for k, rho in enumerate(state["rho"]):
        r, R = state["r"][k:k+2]
        mass.append(rho * ((4*math.pi/3)*(R-r)*(R*R + R*r + r*r)))
    return config, initial, time, frame, mass


def compare(base, first, trial, second):
    if (base / "boundary.toml").read_bytes() != (trial / "boundary.toml").read_bytes():
        raise ValueError("Unequal boundary data")
    cfg, initial, time, a, mass = snapshot(base, first)
    other, start, end, b, trial_mass = snapshot(trial, second)
    if time != end:
        raise ValueError(f"Unequal elapsed times {time} and {end}")
    if cfg != other:
        r = cfg["solver"].pop("dterr_rtol")
        s = other["solver"].pop("dterr_rtol")
        if cfg != other or not 0 < s < r or initial != start:
            raise ValueError("Time refinement requires the same initial state and other controls")
    indices = shared_faces(initial["r"], start["r"])
    for key in ("m", "u"):
        if initial[key] != [start[key][j] for j in indices]:
            raise ValueError(f"Different initial {key} at shared faces")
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


if __name__ == "__main__":
    base, first, trial, second = sys.argv[1:]
    rows = list(compare(Path(base), int(first), Path(trial), int(second)))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
