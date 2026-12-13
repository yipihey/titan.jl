"""Infer the enthalpy contrast carried by the published TDC flux.

python3 -B scripts/cloud_enthalpy.py RUN FIRST LAST FACE > face.csv
python3 -B scripts/cloud_enthalpy.py RUN 0 LAST FACE --temperature 3000 4000 5000
Temperature mode includes face one and the requested face at each first
saved crossing of the central temperature in K, scanning from step zero.
FACE is the one-based shell at the inner side of an interior face.
Output uses cgs. Compare F/w with local energy densities without assuming LTE.
"""
import argparse
import csv
from functools import lru_cache
import math
from pathlib import Path
import sys

from cloud_density import bracket_duration, crossings
from cloud_heat import face_power, powers
from force_window import saved_frames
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


def samples(root, first, last, face, temperature=None):
    if temperature is None:
        if not 1 <= first <= last:
            raise ValueError("Expected an interval of accepted steps")
        for step in range(first,last+1):
            yield dict(step=step, **measure(snapshot(root,step),face))
        return
    if first != 0:
        raise ValueError("First crossings require the initial profile")

    @lru_cache(maxsize=2)
    def get(step):
        return snapshot(root,step)

    frames = saved_frames(root,first,last,precise=True)
    for target,step in crossings(frames,temperature,lambda i:get(i).state["T"][0],
                                 field="logT",select=lambda v:v[0]):
        before,now = get(step-1),get(step)
        dt = bracket_duration(root,step,before.time,now.time,before.time_lo,now.time_lo)
        t = now.state["T"]
        for k in sorted({1,face}):
            h = measure(now,k)
            p = powers(now.frame,now.state,k)
            exchange = math.fsum(now.frame["cv_Q"][:k])
            if not math.isfinite(exchange):
                raise ValueError("Missing turbulent exchange")
            yield dict(nz=len(t),target_K=target,step=step,dt_s=dt,
                       before_K=before.state["T"][0],T1_K=t[0],T2_K=t[1],rho1=now.state["rho"][0],
                       heat_erg_s=p["net_conv_erg_s"],h2_loss_erg_s=p["h2_loss_erg_s"],
                       exchange_erg_s=exchange,**h)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    for name in ("first","last","face"):
        parser.add_argument(name,type=int)
    parser.add_argument("--temperature",type=float,nargs="+")
    for i,row in enumerate(samples(**vars(parser.parse_args()))):
        if i==0:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row),lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
