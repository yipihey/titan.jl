"""Locate the first positive radial velocities and follow the red plateau.

python3 -B scripts/red_reversal.py RUN LAST_STEP [--match FIT FIT_STEP]

With --match, compare complete, verified histories at all common
two-component clocks, including the requested endpoint. A change in
the outer inflow density is part of the reconstruction.
"""
import argparse
import csv
from decimal import Decimal
import json
import math
from pathlib import Path
import sys
import tomllib
from abn02_density import PC_CM, M_SUN, samples, source_profile
from compare_cloud_forces import snapshot
from cloud_prefix import collect
from red_profile import cooling_peak


def history(root,last):
    # The second vertex is the outer edge of the flat part of panel A.
    radius = 10**samples(source_profile(root,red=True),"n_r")[1][0]*PC_CM
    for step in range(last+1):
        snap = snapshot(root,step)
        yield measure(step,snap,radius)


def measure(step,snap,radius):
    s, f = snap.state, snap.frame
    if not all(math.isfinite(v) for v in s["u"]):
        raise ValueError("Nonfinite radial velocity")
    j = max(range(1,len(s["r"])),key=s["u"].__getitem__)
    k = max(i for i,r in enumerate(s["r"]) if r<=radius)
    if not 1<=k<len(s["T"]):
        raise ValueError("Need both plateau and exterior")
    return dict(step=step,time_s=snap.time,face=j,r_pc=s["r"][j]/PC_CM,
               enclosed_msun=s["m"][j]/M_SUN,max_u_km_s=s["u"][j]/1e5,
               outward_faces=sum(u>0 for u in s["u"][1:]),
               centre_K=s["T"][0],centre_g_cm3=s["rho"][0],
               centre_minus_next_K=s["T"][0]-s["T"][1],
               plateau_range_K=max(s["T"][:k])-min(s["T"][:k]),
               max_Pt_P=max(f["cv_PtP"]))


def timeline(files):
    def rows(name):
        return csv.DictReader(files[name].decode().splitlines())
    result = {(0.,0.):(0,0.,0.)}
    # Accumulate the decimal ledgers in one pass, including all steps
    # between two shared endpoints even if the adaptive schedules differ.
    escape = error = Decimal(0)
    for row,budget in zip(rows("solver.csv"),rows("conservation.csv"),strict=True):
        key = (float(row["time_s"]),float(row["time_lo_s"]))
        escape += Decimal(budget["h2_escaped_erg"])
        error += Decimal(budget["imbalance"])
        if not escape.is_finite() or not error.is_finite():
            raise ValueError("Nonfinite energy history")
        result[key] = (int(row["step"]),float(escape),float(error))
    return result


def common_clocks(a,b):
    if max(a)!=max(b):
        raise ValueError("Choose steps with the same complete clock")
    return sorted(a.keys() & b.keys())


def matched(base,last,fit,end):
    paths = [source_profile(root,red=True) for root in (base,fit)]
    if paths[0].read_bytes()!=paths[1].read_bytes():
        raise ValueError("Different red source data")
    radius = 10**samples(paths[0],"n_r")[1][0]*PC_CM
    outer = []
    for root,expect in ((base,False),(fit,True)):
        args = json.loads((root/"provenance.json").read_text())["args"]
        if ("--red-density" in args)!=expect:
            raise ValueError("Expected panel B control then integrated red density")
        bc = tomllib.loads((root/"boundary.toml").read_text())
        del bc["rho_outer"]
        outer.append(bc)
    if outer[0]!=outer[1]:
        raise ValueError("Unexpected boundary change")
    a,b = timeline(collect(base,last)),timeline(collect(fit,end))
    for key in common_clocks(a,b):
        reference = snapshot(base,a[key][0])
        trial = snapshot(fit,b[key][0])
        if reference.config!=trial.config or reference.state["r"]!=trial.state["r"]:
            raise ValueError("Changed configuration or grid")
        for label,snap,(step,escape,error) in (("mass",reference,a[key]),("density",trial,b[key])):
            if snap.time!=key[0]:
                raise ValueError("Checkpoint clock mismatch")
            yield dict(profile=label,**measure(step,snap,radius),time_lo_s=key[1],
                       **cooling_peak(snap),escaped_erg=escape,imbalance_erg=error)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("--match",nargs=2,metavar=("FIT","FIT_STEP"))
    args = parser.parse_args()
    rows = list(matched(args.root,args.last,Path(args.match[0]),int(args.match[1]))
                if args.match else history(args.root,args.last))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
