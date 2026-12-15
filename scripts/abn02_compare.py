"""Compare Titan to ABN02 Figure 2 at the plotted vertices.

python3 -B scripts/abn02_compare.py RUN STEP red|third [--summary]
The clock is measured from the simulation's own initial output. A
nonzero offset from the figure time denotes a different physical epoch.
"""
import argparse
from bisect import bisect_left
import csv
import json
import math
from pathlib import Path
from statistics import median
import sys

from abn02_density import M_SUN, PARTICLE_G, PC_CM, source_profile
from compare_cloud_forces import snapshot

ROOT = Path(__file__).resolve().parents[1]
THIRD = ROOT/"docs/verification/red/third/third.csv"
YEAR = 31557600.


def interpolate(axis,values,x):
    """Interpolation in the plotting coordinates, with no continuation."""
    j = bisect_left(axis,x)
    if j<len(axis) and x==axis[j]:
        return values[j]
    if not 0<j<len(axis):
        return None
    f = (x-axis[j-1])/(axis[j]-axis[j-1])
    return values[j-1]+f*(values[j]-values[j-1])


def profiles(snap):
    # Match the explorer cell positions. Enclosed gas mass belongs
    # on faces. The sign of the velocity is positive outward.
    s = snap.state
    r,m = s["r"],s["m"]
    X = snap.config["microphysics"]["x_primordial"]
    if not all(a<b for v in (r,m) for a,b in zip(v,v[1:])):
        raise ValueError("Non-increasing gas mass or radius")
    rc = [math.log10(b*math.cbrt((1+(a/b)**3)/2)/PC_CM) for a,b in zip([0.,*r[1:-1]],r[1:])]
    mc = [math.log10((a+b)/(2*M_SUN)) for a,b in zip([0.,*m[1:-1]],m[1:])]
    data = dict(n_r=(rc,[math.log10(d/PARTICLE_G) for d in s["rho"]]),
                M_r=([math.log10(x/PC_CM) for x in r[1:]],[math.log10(x/M_SUN) for x in m[1:]]),
                fH2_M=(mc,[math.log10(x*X) for x in s["x_chem_2"]]),
                T_M=(mc,[math.log10(t) for t in s["T"]]),
                vr_M=(mc,[(a+b)/2e5 for a,b in zip(s["u"],s["u"][1:])]))
    for axis,values in data.values():
        if len(axis)!=len(values) or not all(a<b for a,b in zip(axis,axis[1:])):
            raise ValueError("Invalid profile grid")
        if not all(map(math.isfinite,axis+values)):
            raise ValueError("Invalid samples")
    return data


def compare(root,step,epoch):
    args = json.loads((root/"provenance.json").read_text())["args"]
    red = args[:2]==["run","eulerian"]
    source = source_profile(root,red=red)
    if source.read_bytes() != (ROOT/"data"/source.name).read_bytes():
        raise ValueError("Different starting profile")
    yield from compare_snapshot(snapshot(root,step),step,epoch,red=red)


def compare_snapshot(snap,step,epoch,*,red):
    """Compare a checked material snapshot with the selected figure."""
    table = THIRD if epoch=="third" else ROOT/"data/abn02_red_fig2.csv"
    target = (0 if red else 9000000)+(300000 if epoch=="third" else 0)
    dt = math.fsum([snap.time,-target*YEAR,snap.time_lo])
    data = profiles(snap)
    with table.open() as f:
        for row in csv.DictReader(line for line in f if not line.startswith("#")):
            curve = row["curve"]
            if curve not in data:
                continue
            x,y = float(row["x"]),float(row["y"])
            value = interpolate(*data[curve],x)
            yield dict(step=step,time_s=snap.time,time_lo_s=snap.time_lo,epoch=epoch,
                       nominal_yr=target,offset_yr=dt/YEAR,curve=curve,x=x,abn02=y,titan=value,
                       difference=None if value is None else value-y)


def summarize(rows):
    for curve in dict.fromkeys(r["curve"] for r in rows):
        group = [r for r in rows if r["curve"]==curve]
        covered = [r for r in group if r["difference"] is not None]
        info = {k:group[0][k] for k in ("step","time_s","time_lo_s","epoch","nominal_yr","offset_yr","curve")}
        diff = [r["difference"] for r in covered]
        peak = max(covered,key=lambda r:abs(r["difference"]),default=None)
        yield dict(**info,unit="km/s" if curve=="vr_M" else "dex",
                   covered=len(covered),vertices=len(group),
                   median=median(diff) if diff else None,
                   median_abs=median(map(abs,diff)) if diff else None,
                   max_abs=abs(peak["difference"]) if peak else None,
                   x_at_max=peak["x"] if peak else None)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("step",type=int)
    parser.add_argument("epoch",choices=["red","third"])
    parser.add_argument("--summary",action="store_true")
    args = parser.parse_args()
    rows = list(compare(args.root,args.step,args.epoch))
    if args.summary:
        rows = list(summarize(rows))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
