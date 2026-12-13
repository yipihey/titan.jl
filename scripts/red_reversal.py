"""Locate the first positive radial velocities and follow the red plateau.

python3 -B scripts/red_reversal.py RUN LAST_STEP
"""
import csv
import math
from pathlib import Path
import sys
from abn02_density import PC_CM, M_SUN, samples, source_profile
from compare_cloud_forces import snapshot


def history(root,last):
    # The second vertex is the outer edge of the flat part of panel A.
    radius = 10**samples(source_profile(root,red=True),"n_r")[1][0]*PC_CM
    for step in range(last+1):
        snap = snapshot(root,step)
        s, f = snap.state, snap.frame
        if not all(math.isfinite(v) for v in s["u"]):
            raise ValueError("Nonfinite radial velocity")
        j = max(range(1,len(s["r"])),key=s["u"].__getitem__)
        k = max(i for i,r in enumerate(s["r"]) if r<=radius)
        if not 1<=k<len(s["T"]):
            raise ValueError("Need both plateau and exterior")
        yield dict(step=step,time_s=snap.time,face=j,r_pc=s["r"][j]/PC_CM,
                   enclosed_msun=s["m"][j]/M_SUN,max_u_km_s=s["u"][j]/1e5,
                   outward_faces=sum(u>0 for u in s["u"][1:]),
                   centre_K=s["T"][0],centre_g_cm3=s["rho"][0],
                   centre_minus_next_K=s["T"][0]-s["T"][1],
                   plateau_range_K=max(s["T"][:k])-min(s["T"][:k]),
                   max_Pt_P=max(f["cv_PtP"]))


if __name__=="__main__":
    rows = list(history(Path(sys.argv[1]),int(sys.argv[2])))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
