"""Verify two-sided convective power and identify where H2 gas cooling originates.

python3 -B test/check_cloud_shell.py RUN SHELL_DIR FIRST LAST SHELL
python3 -B test/check_cloud_shell.py --profiles RUN STEP [STEP ...] [--parent RUN]
"""
import argparse
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_enthalpy import measure
from cloud_prefix import continuation_step
from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume
from check_cloud_energy import numbers, f32


def line_profile(state,frame):
    """Signed shell losses, with the largest contributor to positive cooling."""
    radii = state["r"]
    rates = [x*shell_volume(a,b) for x,a,b in
             zip(frame["h2_line_net"],radii[:-1],radii[1:],strict=True)]
    if not rates or not all(map(math.isfinite,rates)):
        raise ValueError("Invalid H2 profile")
    peak = max(range(len(rates)),key=rates.__getitem__)
    return rates, peak+1 if rates[peak]>0 else None


def profiles(root,steps,*,parent=None):
    first = 0 if parent is None else continuation_step(parent,root)
    for step in steps:
        if step < first:
            raise ValueError("Profile precedes the first checkpoint of this run")
        snap = snapshot(root,step,initial_root=parent)
        rates,_ = line_profile(snap.state,snap.frame)
        for j,power in enumerate(rates):
            yield dict(step=step,zone=j+1,outer_cm=snap.state["r"][j+1],power=power)


def sample(snap,step,k,gas,props,faces):
    i = k-1
    if not 1 < k < len(snap.mass)-1:
        raise ValueError("Expected two interior neighbours")
    for data,zones in ((gas,[k-1,k,k+1]),(props,[k-1,k,k+1]),(faces,[k-1,k])):
        if ([r["zone"] for r in data]!=zones or
            any(r["step"]!=step or r["time_s"]!=snap.time for r in data)):
            raise ValueError("Misaligned step, time or shell")
    s,f = snap.state,snap.frame
    for g,p in zip(gas,props,strict=True):
        j = int(g["zone"])-1
        if not (g["T_K"]==p["T_K"]==s["T"][j] and g["rho"]==p["rho"]==s["rho"][j]
                and g["mass_g"]==snap.mass[j] and f32(g["conv"])==f["cv_heat"][j]
                and g["line"]==-f["h2_line_net"][j]/s["rho"][j]):
            raise ValueError("Thermal state differs from checkpoint or frame")
    for row,j in zip(faces,(i,k),strict=True):
        published = measure(snap,j)
        if (row["speed"]!=s["w"][j] or row["r_cm"]!=s["r"][j] or
                not abs(row["power"]-published["power_erg_s"])<=published["error_erg_s"]):
            raise ValueError("Face power differs from adjoining shells")
    inner,outer = faces
    mass = snap.mass[i]
    conv = (inner["power"]-outer["power"])/mass
    if conv!=gas[1]["conv"]:
        raise ValueError("Convective heat differs from power difference")
    loss,peak = line_profile(s,f)
    positive = math.fsum(max(x,0.) for x in loss)
    p = props[1]
    return dict(step=step,time_s=snap.time,shell=k,T_K=p["T_K"],rho=p["rho"],
        hottest=1+max(range(len(snap.mass)),key=s["T"].__getitem__),peak_cooling=peak,
        h2_erg_s=loss[i],h2_net_erg_s=math.fsum(loss),
        share=max(0.,loss[i])/positive if positive else None,
        conv_erg_g_s=conv,line_erg_g_s=gas[1]["line"],total_erg_g_s=gas[1]["total"],
        gas_conv_erg_g_s=(inner["gas_power"]-outer["gas_power"])/mass,
        lte_over_field=p["equilibrium"]/p["energy"] if p["energy"]>0 else None,
        cp_over_gas=p["cp"]/p["gas_cp"] if p["gas_cp"] else None)


def history(root,path,first,last,k):
    data = [numbers(path/name) for name in ("energy.csv","response.csv","faces.csv")]
    for step in range(first,last+1):
        blocks = [[next(it,None) for _ in range(n)] for it,n in zip(data,(3,3,2))]
        if any(None in b for b in blocks):
            raise ValueError("Incomplete replay")
        yield sample(snapshot(root,step),step,k,*blocks)
    if any(next(it,None) is not None for it in data):
        raise ValueError("Unexpected trailing records")


if __name__=="__main__":
    if sys.argv[1:2]==["--profiles"]:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--profiles",type=Path,required=True)
        parser.add_argument("steps",type=int,nargs="+")
        parser.add_argument("--parent",type=Path,help="Original run for an exact continuation")
        args = parser.parse_args()
        rows = list(profiles(args.profiles,args.steps,parent=args.parent))
    else:
        rows = list(history(Path(sys.argv[1]),Path(sys.argv[2]),*map(int,sys.argv[3:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
