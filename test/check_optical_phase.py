"""Localize optical luminosity changes without differencing cell-averaged fluxes.

For Run 104 the outer boundary of shell 46 begins the previously studied
thin transport interval. All radial indices count enclosed shells.
"""
from itertools import groupby
from math import fsum, log10, pi
from pathlib import Path
import sys

from check_cloud_energy import f32
from check_front_history import interval
from cloud_centre import L_SUN
from cloud_prefix import performance_clock
from cloud_spectrum import check
from compare_cloud_states import checkpoint_frames
from compare_projection_window import save


def gains(lum):
    """Signed change across each shell, including the central sphere."""
    check(lum[0]==0 and lum[-1]>0, "Expected central symmetry and outward total")
    return [outer-inner for inner,outer in zip(lum,lum[1:])]


def sample(frame,s,shock):
    face=46
    r=s["r"]
    lum=[4*pi*x*x*f/L_SUN for x,f in zip(r,s["F_2"],strict=True)]
    for i in range(face):
        check(f32((lum[i]+lum[i+1])/2)==frame["L_2"][i],"Inconsistent shell luminosity")
    gain=gains(lum[:face+1])
    k=1+gain.index(max(gain))
    check(1<k<face and 1<=shock<face,"Peak or shock outside sampled interior")
    i=k-1
    check(f32(log10(s["T"][i]))==frame["logT"][i],"Inconsistent shell temperature")
    return dict(shock=shock,L46=lum[face],L58=lum[58],L65=lum[65],
                shell=k,inner=lum[i],outer=lum[k],delta=gain[i],
                previous=gain[i-1],following=gain[i+1],
                T=s["T"][i],xH2=frame["xH2"][i],
                tau=10**frame["logkap_2"][i]*s["rho"][i]*(r[k]-r[i]))


def events(rows):
    """Strict interior extrema and changes of the candidate shock face."""
    for i in range(1,len(rows)):
        a,b=rows[i-1:i+1]
        if b["shock"]!=a["shock"]:
            yield dict(event="crossing",**b)
        if i+1==len(rows):
            break
        c=rows[i+1]
        if a["L46"]<b["L46"]>c["L46"]:
            yield dict(event="maximum",**b)
        if a["L46"]>b["L46"]<c["L46"]:
            yield dict(event="minimum",**b)


def measure(root,first,last):
    # Validate the original ledger from its first row even for a late window.
    accepted=[p for p in interval(root,1862,last) if p["accepted"] and p["step"]>=first]
    check([p["step"] for p in accepted]==list(range(first,last+1)),"Missing accepted step")
    grid=None
    for p,(frame,step,s) in zip(accepted,checkpoint_frames(root,first,last),strict=True):
        if grid is None:
            grid=s["r"]
            start=performance_clock(step)
        check(s["r"]==grid and p["step"]==int(step["step"]),"Grid or step mismatch")
        hi,lo=performance_clock(step)
        yield dict(step=p["step"],days=fsum((hi,-start[0],lo,-start[1]))/86400,
                   **sample(frame,s,p["shock_end"]),family=p["family"],
                   component=p["component"],zone=p["k"])


def report(root,last,out,*,first=1863):
    rows=list(measure(root,first,last))
    out.mkdir()
    save(out/"events.csv",events(rows))
    def periods():
        for shock,it in groupby(rows,key=lambda r:r["shock"]):
            period=list(it)
            optical=[r for r in period if r["family"]=="E" and r["component"]==2]
            yield dict(shock=shock,first=period[0]["step"],last=period[-1]["step"],
                       steps=len(period),optical=len(optical),
                       zone_min=min((r["zone"] for r in optical),default=None),
                       zone_max=max((r["zone"] for r in optical),default=None))
    save(out/"periods.csv",periods())


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("out",type=Path)
    parser.add_argument("--first",type=int,default=1863)
    args=parser.parse_args()
    report(args.run,args.last,args.out,first=args.first)
