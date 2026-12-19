"""Compare the face heat flux to the speed history in a cloud_shell replay."""
import argparse
import csv
import math
from pathlib import Path
import sys


def samples(path, zones):
    seen = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key = int(row["step"]), int(row["zone"])
            if key[1] in zones:
                if key in seen:
                    raise ValueError(f"duplicate {key} in {path}")
                seen[key] = {name: float(value) for name, value in row.items()}
    return seen


def radiation_cp(energy, rho, temperature, delta):
    """Explicit equilibrium terms in the coupled isobaric derivative."""
    direct = 4 * energy / (rho * temperature)
    return direct, direct * delta / 3


def transport(root, face):
    """Integrate since the first sampled state. No extrapolation to startup."""
    faces = samples(root / "faces.csv", (face,))
    gas = samples(root / "energy.csv", (face, face + 1))
    response = samples(root / "response.csv", (face, face + 1))
    if not faces or len(gas) != 2 * len(faces) or gas.keys() != response.keys():
        raise ValueError("expected one pair of shells per endpoint")
    previous = None
    travel = energy = mass = 0.0
    for (step, k), f in sorted(faces.items()):
        a, b = gas[step, k], gas[step, k+1]
        w, t = f["speed"], f["time_s"]
        if not (t == a["time_s"] == b["time_s"] and w == a["w_outer"] and w >= 0):
            raise ValueError(f"inconsistent endpoint {step}")
        if f["rho"] != (a["rho"] + b["rho"]) / 2 or f["T"] != (a["T_K"] + b["T_K"]) / 2:
            raise ValueError(f"inconsistent face means at {step}")
        mdot = 4 * math.pi * f["r_cm"]**2 * f["rho"] * w
        q = f["cp"] * f["T"] * f["theta"]
        # A short product and independent area/flux evaluation. Allow
        # roundoff from the different multiplication order in the replay.
        if not math.isclose(mdot * q, f["power"], rel_tol=16 * sys.float_info.epsilon):
            raise ValueError(f"enthalpy flux mismatch at {step}")
        pressures, radiation = [], []
        for j, zone in ((k, a), (k+1, b)):
            parcel = response[step, j]
            if any(parcel[key] != zone[key] for key in ("time_s", "T_K", "rho")):
                raise ValueError(f"mismatched parcel at {step} shell {j}")
            pressures.append(parcel["gas_pressure"])
            # dh = de - P dln(rho)/rho at fixed total pressure.
            # Keep each zone's *full* isobaric density response. The
            # arithmetic face average comes after differentiation.
            radiation.append(radiation_cp(parcel["equilibrium"], parcel["rho"],
                                           parcel["T_K"], parcel["delta"]))
        h = 2.5 * sum(pressures) / (a["rho"] + b["rho"])
        factor = 0.5 * f["T"] * f["theta"]
        direct = factor * sum(r[0] for r in radiation)
        expansion = factor * sum(r[1] for r in radiation)
        outer = factor * sum(radiation[1])
        if previous is not None:
            n, start, speed, rate, power = previous
            if step != n + 1 or t <= start:
                raise ValueError(f"gap or time reversal at {step}")
            half = (t - start) / 2
            travel += half * (speed + w)
            mass += half * (rate + mdot)
            energy += half * (power + f["power"])
        previous = step, t, w, mdot, f["power"]
        yield dict(step=step, face=k, time_s=t, speed_cm_s=w, path_cm=travel,
                   path_over_half_ell=2*travel/f["ell"], mass_scale_g=mass,
                   mass_over_inner=mass/a["mass_g"], heat_erg=energy,
                   delta_h=q, h_trans=h, delta_h_over_trans=q/h,
                   deficit=f["deficit"], radiation_direct=direct,
                   radiation_expansion=expansion, radiation_outer=outer,
                   material_remainder=math.fsum((q, -direct, -expansion)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("face", type=int)
    args = parser.parse_args()
    for index, row in enumerate(transport(args.replay, args.face)):
        if not index:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
