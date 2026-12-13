"""Integrate endpoint convection and H2 loss in a regular spherical cloud.

python3 -B scripts/cloud_heat.py RUN FIRST LAST > heat.csv
Requires h5dump and a profile and checkpoint per step. Positive heat enters
gas. Positive luminosity leaves the region. These are instantaneous powers,
not a time-integrated energy equation.
"""
import csv
import math
from pathlib import Path
import struct
import sys
import tomllib

from cloud_centre import L_SUN, M_SUN
from compare_cloud_states import checkpoint_frames
from force_window import measure


def powers(frame, state, count):
    r, rho = state["r"], state["rho"]
    if len(r) != len(rho)+1 or r[0] != 0 or not 1 <= count <= len(rho):
        raise ValueError("Invalid centre or region")
    heat, loss, mass = [], [], []
    for k in range(count):
        a, b = r[k:k+2]
        if not a < b or not rho[k] > 0:
            raise ValueError("Invalid shell")
        if struct.pack("<f", math.log10(rho[k])) != struct.pack("<f", frame["logrho"][k]):
            raise ValueError("Inconsistent density")
        volume = (4*math.pi/3)*(b-a)*(b*b+b*a+a*a)
        mass.append(rho[k]*volume)
        heat.append(frame["cv_heat"][k]*mass[-1])
        loss.append(frame["h2_line_net"][k]*volume)
    # L_conv is the mean of the two faces. The heat deposited in the
    # last shell equals inner minus outer power. Recover the outer face.
    outer = frame["L_conv"][count-1]*L_SUN - heat[-1]/2
    line = frame["h2_L"][count-1]*L_SUN
    if not all(map(math.isfinite, [outer,line,*heat,*loss])):
        raise ValueError("Incomplete powers")
    pos = math.fsum(max(x,0.) for x in heat)
    neg = math.fsum(max(-x,0.) for x in heat)
    net = math.fsum(heat)
    cool = math.fsum(loss)
    return dict(shells=count, mass_solar=math.fsum(mass)/M_SUN,
                heating_erg_s=pos, cooling_erg_s=neg, net_conv_erg_s=net,
                h2_loss_erg_s=cool, conv_out_erg_s=outer, h2_out_erg_s=line,
                conv_gap_erg_s=net+outer, h2_gap_erg_s=cool-line,
                conv_over_h2=net/cool if cool else None)


def history(root, first, last):
    mesh = tomllib.loads((root/"config.toml").read_text())["mesh"]
    if mesh["geometry"] != "spherical" or not mesh["regular_centre"]:
        raise ValueError("Expected spherical cloud with regular centre")
    for frame, step, state in checkpoint_frames(root, first, last):
        core = measure(frame, step, 0.5)
        for region, n in (("centre",1), ("half",core["core_shells"]), ("all",len(state["rho"]))):
            yield dict(step=step["step"], time_s=step["t_s"], region=region,
                       **powers(frame,state,n))


if __name__ == "__main__":
    root, first, last = sys.argv[1:]
    writer = None
    for row in history(Path(root),int(first),int(last)):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
