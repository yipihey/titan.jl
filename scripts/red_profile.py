"""Audit the red dotted cloud at step zero and refine the sampling offline.

python3 -B scripts/red_profile.py RUN > red.csv
python3 -B scripts/red_profile.py RUN --startup LAST_STEP > startup.csv
The diagnostic never advances a state. Panel A integrals are omitted for
shells that extend past its last measured radius.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from abn02_density import M_SUN, PC_CM, PARTICLE_G, particles_in_shell, samples, source_profile
from abn02_initial import audit, interpolate, verify
from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume


def compare(root):
    table = source_profile(root,red=True)
    n = [(10**x*PC_CM,10**y) for x,y in samples(table,"n_r")]
    m = samples(table,"M_r")
    # The first red segment is a central plateau. For a power-law
    # M(r) the ratio of the two density limits at a knot equals
    # the ratio of the two logarithmic slopes there.
    rc = n[1][0]
    mc = M_SUN*10**interpolate(m,math.log10(rc/PC_CM))
    faces = list(audit(root))
    saved = snapshot(root,0).state
    if not all(v<0 for v in saved["u"][1:]):
        raise ValueError("Outflow in a red initial profile")
    grid = saved["r"]
    if len(faces)<3:
        raise ValueError("Need interior and exterior samples")
    for factor in (1,2,4,8):
        count = factor*(len(faces)-1)
        r = [0.]+[10**(math.log10(grid[1])+i/count*math.log10(grid[-1]/grid[1])) for i in range(count)]+[grid[-1]]
        masses = [mc*(a/rc)**3 if a<=rc else M_SUN*10**interpolate(m,math.log10(a/PC_CM)) for a in r]
        rho, density, a_mass = [],[],[]
        for i,(a,b) in enumerate(zip(r,r[1:])):
            V=shell_volume(a,b)
            rho.append(mc/shell_volume(0,rc) if b<=rc else (masses[i+1]-masses[i])/V)
            if factor==1:
                verify("radius",grid[i+1],b)
                verify("gas density",saved["rho"][i],rho[-1],max(rho[-1],masses[i+1]/V))
            if b<=n[-1][0]:
                a_mass.append(PARTICLE_G*particles_in_shell(a,b,n))
                density.append(a_mass[-1]/V)
        j = max(range(1,len(rho)),key=lambda k:rho[k]/rho[k-1])
        if j>=len(density):
            raise ValueError("Peak outside panel A")
        yield dict(shells=len(rho),face=j,r_pc=r[j]/PC_CM,enclosed_msun=masses[j]/M_SUN,
                   rho_ratio_B=rho[j]/rho[j-1],rho_ratio_A=density[j]/density[j-1],
                   pressure_over_gravity=faces[j-1]["support"] if factor==1 else None,
                   shared_outer_pc=r[len(density)]/PC_CM,
                   shared_M_A=math.fsum(a_mass)/M_SUN,shared_M_B=masses[len(density)]/M_SUN)


def startup(root, last):
    """Use checkpoint volumes and temperatures with the matching frame's line rates."""
    if last < 0:
        raise ValueError("Negative last step")
    for step in range(last+1):
        snap = snapshot(root,step)
        s, f = snap.state, snap.frame
        rho, t = s["rho"], s["T"]
        yield dict(step=step,time_s=snap.time,centre_K=t[0],centre_minus_next_K=t[0]-t[1],
                   peak_density_shell=rho.index(max(rho))+1,
                   max_face_cm_s=max(s["u"][1:]),max_Pt_P=max(f["cv_PtP"]),
                   **cooling_peak(snap))


def cooling_peak(snap):
    f,rho = snap.frame,snap.state["rho"]
    power = [max(loss*dm/d,0.0) for loss,dm,d in
             zip(f["h2_line_net"],snap.mass,rho,strict=True)]
    total = math.fsum(power)
    if not math.isfinite(total):
        raise ValueError(f"Nonfinite H2 power at time {snap.time}")
    return dict(peak_cooling_shell=power.index(max(power))+1 if total else None,
                peak_positive_fraction=max(power)/total if total else None)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("--startup",type=int,metavar="LAST_STEP")
    args = parser.parse_args()
    rows = compare(args.root) if args.startup is None else startup(args.root,args.startup)
    first = next(rows)
    out = csv.DictWriter(sys.stdout,fieldnames=first,lineterminator="\n")
    out.writeheader()
    out.writerow(first)
    out.writerows(rows)
