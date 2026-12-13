"""Infer the enthalpy contrast carried by the published TDC flux.

python3 -B scripts/cloud_enthalpy.py RUN FIRST LAST FACE > face.csv
FACE is the one-based shell at the inner side of an interior face.
Output uses cgs. Compare F/w with local energy densities without assuming LTE.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_heat import face_power
from cloud_face import A_RAD
from cloud_chemistry import M_H
from compare_cloud_forces import snapshot

K_BOLTZ = 1.380649e-16  # erg/K, src/Constants.jl


def measure(snap, face):
    state, frame = snap.state, snap.frame
    if not snap.config["convection"]["enabled"]:
        raise ValueError("Expected a convective cloud")
    if not 1 <= face < len(snap.mass):
        raise ValueError("Expected an interior face")
    i, j = face-1, face
    estimates = [face_power(frame["L_conv"][k], frame["cv_heat"][k], snap.mass[k], inner=k==j)
                 for k in (i,j)]
    (power,err),(other,bound) = sorted(estimates,key=lambda x:x[1])
    if not math.isfinite(err+bound) or not (abs(power-other) <= err+bound):
        raise ValueError("Inconsistent neighbouring luminosities")
    r, w = state["r"][face], state["w"][face]
    if not w and abs(power) > err:
        raise ValueError("Nonzero flux at rest")
    area = 4*math.pi*r*r
    ng = snap.config["radiation"]["ngroups"]
    def mean(f):
        return (f(i)+f(j))/2
    groups = mean(lambda k: math.fsum(state[f"E_{g}"][k] for g in range(1,ng+1)))
    lte = A_RAD*mean(lambda k: state["T"][k]**4)
    gas = K_BOLTZ/M_H*mean(lambda k: state["rho"][k]*state["T"][k])
    if not all(0 < v < math.inf for v in (groups,lte,gas,area,err)):
        raise ValueError("Invalid power uncertainty or energy scale")
    # A small signed Newton remainder in w is not a positive parcel speed.
    # Preserve the measured power even when its sign is below export precision.
    resolved = w > 0 and abs(power) > err
    contrast = power/area/w if resolved else None
    return dict(time_s=snap.time, face=face, radius_cm=r, speed_cm_s=w,
                power_erg_s=power, error_erg_s=err, flux=power/area,
                radiation=groups, equilibrium=lte, thermal_scale=gas,
                contrast=contrast, over_radiation=contrast/groups if resolved else None,
                over_thermal=contrast/gas if resolved else None)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    first,last,face = map(int,sys.argv[2:])
    if not 1 <= first <= last:
        raise ValueError("Expected an interval of accepted steps")
    for step in range(first,last+1):
        row = dict(step=step, **measure(snapshot(root,step),face))
        if step == first:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row),lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
