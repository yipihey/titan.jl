"""Screen interior radiation fluxes against adjacent cell energies.

Run with one or more Titan checkpoints. The CSV uses cgs units and one-based
indices. A face above both adjacent cE values deserves inspection. The data
are staggered, so this is not a local causality test or an acceptance rule.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from compare_cloud_states import read

C_LIGHT = 2.99792458e10  # cm/s


def screen(energy, flux):
    if len(energy) < 2 or len(flux) != len(energy) + 1:
        raise ValueError("Expected at least two zones with one extra flux face")
    if not all(math.isfinite(v) and v >= 0 for v in energy) or not all(map(math.isfinite, flux)):
        raise ValueError("Expected finite fluxes and finite nonnegative energies")
    worst_ratio, worst_excess = -1, -1
    above = 0
    for j in range(1, len(energy)):
        scale = max(energy[j-1], energy[j])
        value = abs(flux[j]) / C_LIGHT
        ratio = value / scale if scale else (math.inf if value else 0.)
        excess = max(0., value - scale)
        above += excess > 0
        if ratio > worst_ratio:
            worst_ratio, ratio_face = ratio, j + 1
        if excess > worst_excess:
            worst_excess, excess_face = excess, j + 1
    return dict(interior_faces=len(energy)-1, above_both=above,
                max_ratio=worst_ratio, ratio_face=ratio_face if worst_ratio else None,
                max_excess_erg_cm3=worst_excess, excess_face=excess_face if above else None,
                max_energy_erg_cm3=max(energy))


def rows(paths):
    for path in paths:
        _, time, data = read(path)
        groups = [name[2:] for name in data if name.startswith("E_")]
        if not groups or len(groups) != sum(k.startswith("F_") for k in data):
            raise ValueError("Expected matching radiation groups")
        for group in groups:
            yield dict(checkpoint=path.name, time_s=time, group=group,
                       **screen(data["E_"+group], data["F_"+group]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkpoint", nargs="+", type=Path)
    writer = None
    for row in rows(parser.parse_args().checkpoint):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
