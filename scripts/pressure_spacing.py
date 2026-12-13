"""Compare one Float64 pressure increment with the jump that balances gravity.

python3 -B scripts/pressure_spacing.py RUN ENERGY_CSV FACE > spacing.csv
Use cloud_energy.jl with at least FACE+1 shells. FACE is the number of
the shell just inside the interface, counting from one. Units are cgs.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import struct
import sys

from compare_cloud_forces import snapshot


def measure(snap,step,face,rows):
    if not 1 <= face < len(snap.mass):
        raise ValueError("Expected an interior face")
    if [int(row["zone"]) for row in rows] != list(range(1,len(rows)+1)) or len(rows)<=face:
        raise ValueError("Expected successive shells on both sides of the face")
    pair = rows[face-1:face+1]
    for i,row in enumerate(pair,face-1):
        if (int(row["step"]) != step or float(row["time_s"]) != snap.time
                or float(row["rho"]) != snap.state["rho"][i]
                or float(row["T_K"]) != snap.state["T"][i]):
            raise ValueError("Endpoint differs from checkpoint")
    r = snap.state["r"][face]
    mass = (snap.mass[face-1]+snap.mass[face])/2
    left,right = (float(row["pressure"]) for row in pair)
    g = -snap.frame["mom_gravity"][face-1]
    if not all(0 < v < math.inf for v in (mass,left,right,g,r)):
        raise ValueError("Expected positive finite mass, pressure, gravity magnitude and radius")
    area = 4*math.pi*r*r
    jump = left-right
    # The published face acceleration is rounded to Float32.
    acc, = struct.unpack("f",struct.pack("f",area*jump/mass))
    if acc != snap.frame["mom_pressure"][face-1]:
        raise ValueError("Pressure difference fails to reproduce the saved force")
    balance = g*mass/area
    spacing = math.ulp(left)
    return dict(step=step,time_s=snap.time,face=face,radius_cm=r,left=left,right=right,
                jump=jump,spacing=spacing,balance=balance,jump_in_spacings=jump/spacing,
                spacing_over_balance=spacing/balance)


def history(root,energy,face):
    last = None
    with energy.open() as stream:
        for step,rows in groupby(csv.DictReader(stream),lambda r:int(r["step"])):
            if last is not None and step != last+1:
                raise ValueError("Nonconsecutive endpoints")
            yield measure(snapshot(root,step),step,face,list(rows))
            last = step
    if last is None:
        raise ValueError("Missing endpoint data")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("energy",type=Path)
    parser.add_argument("face",type=int)
    args = parser.parse_args()
    writer = None
    for row in history(args.run,args.energy,args.face):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
