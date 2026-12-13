"""Check the pressure budget of the warm fluctuation implied by the TDC heat flux."""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_travel import samples, transport


def pressure_share(energy, gas_pressure, temperature, change):
    """Increment of isotropic LTE radiation pressure / initial gas pressure."""
    if min(energy, gas_pressure, temperature) <= 0 or change <= -temperature:
        raise ValueError("invalid thermodynamic state")
    # Direct subtraction of fourth powers loses small fluctuations.
    x = change / temperature
    return energy / (3 * gas_pressure) * x * (4 + x * (6 + x * (4 + x)))


def startup(root, face):
    faces = samples(root / "faces.csv", (face,))
    zones = samples(root / "response.csv", (face, face+1))
    previous = None
    built = heat = 0.0
    # transport validates timestamps, means, fluxes and the two shells.
    for row in transport(root, face):
        n, t = row["step"], row["time_s"]
        f = faces[n, face]
        change = f["T"] * f["theta"]
        rate = 2 * f["speed"] * change / f["ell"]
        if previous is not None:
            time, old_rate, old_power = previous
            built += (t-time) * (rate+old_rate) / 2
        power = 4 * math.pi * f["r_cm"]**2 * f["rho"] * f["speed"] * f["cp"] * built
        if previous is not None:
            heat += (t-time) * (power+old_power) / 2
        previous = t, rate, power
        result = dict(step=n, face=face, time_s=t, full_K=change, built_K=built,
                      full_erg=row["heat_erg"], built_erg=heat)
        for name, k in (("inner", face), ("outer", face+1)):
            z = zones[n, k]
            for label, value in (("full", change), ("built", built)):
                result[f"{label}_{name}"] = pressure_share(
                    z["equilibrium"], z["gas_pressure"], z["T_K"], value)
        if not all(map(math.isfinite, result.values())):
            raise ValueError(f"nonfinite pressure test at step {n}")
        yield result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("face", type=int)
    args = parser.parse_args()
    for index, row in enumerate(startup(args.replay, args.face)):
        if not index:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
