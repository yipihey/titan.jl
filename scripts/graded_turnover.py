"""Locate the change of sign in central H₂ chemistry on the two fixed grids."""
from math import fsum
from itertools import accumulate
from pathlib import Path
import sys
import csv
import argparse

from audit_inner_density import M_H, X
from cloud_chemistry import CHANNELS
from compare_cloud_states import shell_volume
from compare_cloud_forces import snapshot
from compare_line_profiles import combine, endpoint, write_table


def turnover(roots,ages,decade=13):
    radius = None
    for root,nz,count,column in zip(roots,(101,137),(1,2),("step","fine_cross"),strict=True):
        first,last = (int(ages[n][column]) for n in (decade,decade+1))
        for step in range(first-1,last+1):
            snap = snapshot(root,step)
            r = snap.state["r"][count]
            if radius is None:
                radius = r
            if r!=radius or len(snap.mass)!=nz or snap.state["r"][0]!=0:
                raise ValueError("Inconsistent central sphere")
            # Exhaust the iterator to verify the line power at the surface.
            shells = list(endpoint(root,step,snap,integrals=True))
            s = combine(shells[:count])
            # Include the zero luminosity at the origin so a positive
            # profile everywhere has zero inward power.
            luminosity = list(accumulate((z["line_erg_s"] for z in shells),initial=0.))
            minimum = min(range(len(luminosity)),key=luminosity.__getitem__)
            peak = max(range(nz),key=lambda i:shells[i]["gas_loss_erg_s"])
            rates = {k:s[k+"_molecules_s"] for k in (*CHANNELS,"net")}
            scale = fsum(abs(rates[k]) for k in CHANNELS)
            if abs(fsum(rates[k] for k in CHANNELS)-rates["net"]) > 2**-23*scale:
                raise ValueError("Unresolved channel sum")
            yield dict(nz=nz,step=step,time_s=snap.time,time_lo_s=snap.time_lo,r_cm=r,
                       nH=s["mass_g"]*X/(M_H*shell_volume(0,r)),T=s["T_mass_K"],
                       xH2=s["xH2"],hydrogen=s["hydrogen"],molecules=s["molecules"],
                       **rates,scale=scale,line_erg_s=s["line_erg_s"],gas_loss_erg_s=s["gas_loss_erg_s"],
                       min_L=luminosity[minimum],min_r_cm=snap.state["r"][minimum],
                       escape=luminosity[-1],peak_shell=peak+1,peak_outer_cm=snap.state["r"][peak+1],
                       peak_loss=shells[peak]["gas_loss_erg_s"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("roots",type=Path,nargs=2)
    parser.add_argument("ages",type=Path)
    parser.add_argument("--decade",type=int,default=13,help="starting log10 hydrogen density in cm^-3")
    args = parser.parse_args()
    with args.ages.open() as f:
        ages = {int(r["logn"]):r for r in csv.DictReader(f)}
    write_table(sys.stdout,list(turnover(args.roots,ages,args.decade)))
