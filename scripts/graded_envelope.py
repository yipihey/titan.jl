"""Compare two nested startup grids on shared faces at identical times."""
import argparse
from math import fsum
from pathlib import Path
import sys

from compare_cloud_forces import shared_faces, snapshot
from compare_line_profiles import nested_rows, write_table


def compare(base,trial,last,inner=60,parts=2):
    if (base/"boundary.toml").read_bytes()!=(trial/"boundary.toml").read_bytes():
        raise ValueError("Changed reservoir")
    for step in range(last+1):
        a,b = (snapshot(root,step) for root in (base,trial))
        if (a.time,a.time_lo)!=(b.time,b.time_lo):
            raise ValueError(f"Clocks diverged at {step}")
        faces = shared_faces(a.state["r"],b.state["r"])
        if (not 1<=inner<=len(a.mass) or parts<2 or
                faces!=[i+min(i,inner)*(parts-1) for i in range(len(a.mass)+1)]):
            raise ValueError("Unexpected refinement pattern")
        # A new pressure fit changes the initial masses and velocities at
        # shared faces. Measure both explicitly before comparing evolution.
        def difference(field):
            return [b.initial[field][j]-a.initial[field][i] for i,j in enumerate(faces)]
        if difference("m")[-1] or a.initial["u"][0] or b.initial["u"][0]:
            raise ValueError("Different total starting mass or moving origin")
        def acceleration_integral(s,k):
            return s.state["u"][k]-s.initial["u"][k]
        du = [acceleration_integral(b,j)-acceleration_integral(a,i) for i,j in enumerate(faces)]
        rows = nested_rows((a,b,faces),base,step,trial,step)
        def relative(group):
            return fsum(abs(r["delta_erg_s"]) for r in group)/fsum(abs(r["line_erg_s"]) for r in group)
        yield dict(step=step,time_s=a.time,time_lo_s=a.time_lo,
                   initial_dm_g=max(map(abs,difference("m"))),initial_du=max(map(abs,difference("u"))),
                   peak_face=max(range(len(du)),key=lambda i:abs(du[i])),
                   max_du=max(map(abs,du)),central_du=du[1],
                   central_dT=rows[0]["trial_T_mass_K"]-rows[0]["T_mass_K"],
                   central_dx=rows[0]["trial_xH2"]-rows[0]["xH2"],
                   luminosity=fsum(r["line_erg_s"] for r in rows),
                   delta_luminosity=fsum(r["delta_erg_s"] for r in rows),
                   shell_L1=relative(rows),inner_L1=relative(rows[:inner]))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("trial",type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("--inner",type=int,default=60,help="Number of subdivided parent shells including core")
    parser.add_argument("--parts",type=int,default=2)
    write_table(sys.stdout,list(compare(**vars(parser.parse_args()))))
