"""Compare nuclear normalization in saved spherical fixed-grid cloud checkpoints.

Use 'python3 -B scripts/cloud_isotopes.py RUN ANCHOR STEP [STEP ...] > drift.csv'.
Requires h5dump, a reflecting inner wall and steady outer mass inflow.
Positive defect_g means the integrated excess of nuclear over gas mass
has increased since ANCHOR. The implied inlet defect is a diagnostic
ratio to the accreted mass, not an observation of the incoming composition.
"""
import argparse
import csv
from fractions import Fraction
from math import pi
from pathlib import Path
import sys
import tomllib

from cloud_binding import CHI_H, M_H
from cloud_prefix import attributes
from compare_cloud_states import checkpoint_config, read, shell_volume

# Titan.Composition.SPECIES, from protons through free neutrons.
MASS_NUMBERS=(1,2,3,4,12,14,16,20,24,28,32,36,40,44,48,52,56,54,1)


def inventory(state):
    """Treat the two density words, binary64 volumes and each Y as exact inputs."""
    if len(state["Y_nuc"]) != len(state["rho"])*len(MASS_NUMBERS) or "Y_nuc_20" in state:
        raise ValueError("Expected 19 nuclear species")
    tail = state.get("rho_lo", [0.]*len(state["rho"]))
    rows = []
    for k, rho in enumerate(state["rho"]):
        volume = shell_volume(*state["r"][k:k+2])
        mass = (Fraction(rho)+Fraction(tail[k]))*Fraction(volume)
        composition = tuple(Fraction(state[f"Y_nuc_{i}"][k])*a
                            for i, a in enumerate(MASS_NUMBERS, 1))
        if mass <= 0 or min(composition) < 0:
            raise ValueError("Nonphysical shell mass or nuclear abundance")
        rows.append((mass, composition))
    return rows


def differences(before, after, inflow):
    """Split the exact change in sum m (A.Y - 1) into mass and abundance terms."""
    carried, changed = [], []
    counts = 0
    by_species = [Fraction(0)]*len(MASS_NUMBERS)
    for (old, x), (mass, y) in zip(before, after, strict=True):
        carried.append((mass-old)*(sum(x)-1))
        changed.append(mass*(sum(y)-sum(x)))
        for i, (a, b) in enumerate(zip(x, y, strict=True)):
            counts += int(a != b)
            by_species[i] += mass*(b-a)
    def total(rows):
        return sum(m*(sum(q)-1) for m, q in rows)
    defect = total(after)-total(before)
    if sum(changed) != sum(by_species) or defect != sum(carried)+sum(changed):
        raise ArithmeticError("Inconsistent nuclear inventory")
    return dict(initial_g=float(total(before)), defect_g=float(defect),
                carried_g=float(sum(carried)), abundance_g=float(sum(changed)),
                outer_ten_g=float(sum(changed[-10:])), changed_entries=counts,
                proton_g=float(by_species[0]), deuterium_g=float(by_species[1]),
                helium4_g=float(by_species[3]), others_g=float(sum(by_species[2:3]+by_species[4:])),
                proton_scale_erg=-float(by_species[0])*CHI_H/M_H,
                gross_g=float(sum(map(abs, changed))), inflow_g=float(inflow),
                implied_inlet_defect=float(defect/inflow),
                outer_defect=float(sum(after[-1][1])-1),
                peak_defect=float(max(abs(sum(x)-1) for m, x in after)))


def inflow_rate(root, state):
    bc = tomllib.loads((root/"boundary.toml").read_text())
    if bc["inner_kind"] != "wall" or bc["outer_kind"] != "inflow":
        raise ValueError("Expected a wall and prescribed inflow")
    rate = -(4*pi*state["r"][-1]**2)*bc["u_outer"]*bc["rho_outer"]
    if not (bc["rho_outer"] > 0 and rate > 0):
        raise ValueError("Expected positive mass inflow")
    return rate


def compare_inventory(root, anchor, steps):
    def load(k):
        file = root/"ck"/f"ck_{k:09d}.h5"
        if int(attributes(file, "/meta/step")[0]) != k:
            raise ValueError("Unexpected checkpoint number")
        return read(file, include_h2=False, precise=True)

    if anchor < 0 or not steps or [anchor, *steps] != sorted(set([anchor, *steps])):
        raise ValueError("Use distinct increasing checkpoint numbers")
    cfg, start, initial = load(anchor)
    config = checkpoint_config(cfg)
    mesh = config["mesh"]
    if (mesh["mode"] != "eulerian" or mesh["geometry"] != "spherical"
            or not config["microphysics"]["include_nucnet"]):
        raise ValueError("Expected a spherical Eulerian nuclear calculation")
    rate = Fraction(inflow_rate(root, initial))
    before = inventory(initial)
    prev = start
    for k in steps:
        config, time, state = load(k)
        if config != cfg or state["r"] != initial["r"] or time <= prev:
            raise ValueError("Changed configuration, grid or non-increasing clock")
        dt = sum(map(Fraction,time))-sum(map(Fraction,start))
        yield dict(anchor=anchor, step=k, elapsed_s=float(dt), max_K=max(state["T"]),
                   **differences(before, inventory(state), rate*dt))
        prev = time


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("anchor", type=int)
    parser.add_argument("steps", type=int, nargs="+")
    args = parser.parse_args()
    rows = list(compare_inventory(args.root, args.anchor, args.steps))
    output = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    output.writeheader()
    output.writerows(rows)
