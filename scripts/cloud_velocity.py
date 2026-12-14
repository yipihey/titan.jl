"""Compare exact face peaks with the explorer's Float32 shell means.

Usage: python3 scripts/cloud_velocity.py RUN FIRST LAST
For fixed Eulerian grids with one central face and one outer face per cell.
"""
import csv
from pathlib import Path
from struct import Struct
import sys

from compare_cloud_states import read

single = Struct("f")


def sample(root, step):
    _, clock, state = read(root / f"ck/ck_{step:09d}.h5", precise=True)
    u = state["u"]
    if len(u) != len(state["rho"]) + 1 or state["r"][0] != 0:
        raise ValueError("Expected a fully resolved spherical centre")
    # Match the archive conversion order, including rounding *before* argmax.
    means = [single.unpack(single.pack((a+b)/2/1e5))[0] for a,b in zip(u,u[1:])]
    peak = max(means)
    face = max(range(1,len(u)), key=u.__getitem__)
    return (step, *clock, peak, means.index(peak)+1, u[face]/1e5, face)


if __name__ == "__main__":
    run, first, last = sys.argv[1:]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("step","time_s","time_lo_s","max_shell_u","max_shell_u_zone",
                     "max_face_km_s","face"))
    for k in range(int(first),int(last)+1):
        writer.writerow(sample(Path(run), k))
