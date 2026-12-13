"""Check the first convecting face against the verified cloud_contrast replay."""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_enthalpy import A_RAD, measure, snapshot
from cloud_travel import radiation_cp


def check(root, row):
    step = int(row["step"])
    s = snapshot(root, step)
    ref = measure(s, 1)
    if int(row["face"]) != 1 or s.state["r"][0] != 0:
        raise ValueError("Expected the first face and regular origin")
    for name in ("time_s", "radius_cm", "speed_cm_s", "power_erg_s", "equilibrium"):
        if float(row[name]) != ref[name]:
            raise ValueError(f"Misaligned {name} at {step}")
    T, rho = s.state["T"][:2], s.state["rho"][:2]
    delta = s.frame["cv_delta"][:2]
    cp, theta, flux = (float(row[k]) for k in ("cp", "theta", "replay_flux"))
    # The sum of two independently rounded Float32 terms carries at
    # most one Float32 relative spacing of their absolute sum.
    if abs(sum(delta)/2 - float(row["delta"])) > 2**-23 * sum(map(abs, delta))/2:
        raise ValueError(f"Expansion mismatch at {step}")
    factor = (sum(rho)/2) * ref["speed_cm_s"] * cp * (sum(T)/2)
    if not math.isclose(factor * theta, flux, rel_tol=16 * sys.float_info.epsilon):
        raise ValueError(f"Flux identity failed at {step}")
    # The face at the origin has zero sup. The cell average is
    # therefore half the driving superadiabaticity at face 1.
    drive = s.config["convection"]["alpha_mlt"] * s.frame["cv_sup"][0]
    terms = [radiation_cp(A_RAD*t**4, d, t, expansion)
             for t, d, expansion in zip(T, rho, delta, strict=True)]
    return dict(step=step, inner_K=T[0], outer_K=T[1], cp=cp,
                inner_rad_share=sum(terms[0])/(2*cp),
                outer_rad_share=sum(terms[1])/(2*cp),
                expansion_share=sum(pair[1] for pair in terms)/(2*cp),
                drive_theta=drive, loss_theta=drive-theta, theta=theta,
                deficit=float(row["deficit"]), flux=flux, speed_cm_s=ref["speed_cm_s"])


if __name__ == "__main__":
    root, replay = map(Path, sys.argv[1:])
    with replay.open() as stream:
        for i, row in enumerate(csv.DictReader(stream)):
            sample = check(root, row)
            if not i:
                writer = csv.DictWriter(sys.stdout, fieldnames=sample, lineterminator="\n")
                writer.writeheader()
            writer.writerow(sample)
