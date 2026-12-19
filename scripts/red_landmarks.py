"""Compare integrated red density with every panel B knot in the fitted range."""
import csv
import math
from pathlib import Path
import sys
from abn02_density import M_SUN, PC_CM, particles_in_shell, samples, source_profile
from abn02_initial import red_envelope, verify
from compare_cloud_forces import snapshot


def landmarks(root):
    path = source_profile(root,red=True)
    n,m = (samples(path,k) for k in ("n_r","M_r"))
    s = snapshot(root,0).state
    edge = s["r"][-1]/PC_CM
    fit = red_envelope(n,m,edge)
    for r,mass in zip(s["r"][1:],s["m"][1:],strict=True):
        verify("integrated face mass",particles_in_shell(0,r,fit),mass)
    for x,y in m:
        if n[1][0]<=x<=math.log10(edge):
            mass = particles_in_shell(0,10**x*PC_CM,fit)/M_SUN
            yield dict(r_pc=10**x,panel_b_msun=10**y,integral_msun=mass,
                       relative_error=mass/10**y-1)


if __name__=="__main__":
    rows = list(landmarks(Path(sys.argv[1])))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
