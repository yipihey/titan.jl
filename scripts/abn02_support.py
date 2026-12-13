"""Compare initial pressure support and later changes on the same ABN02 mesh."""
import argparse
import csv
import math
from pathlib import Path
import sys
import tomllib

from abn02_density import M_SUN, PC_CM, source_profile
from abn02_initial import support_join
from compare_cloud_forces import check_gravity, snapshot, through_radius


def validate(base,trial):
    if source_profile(base).read_bytes()!=source_profile(trial).read_bytes():
        raise ValueError("Different input data")
    if any((base/name).read_bytes()!=(trial/name).read_bytes() for name in
           ("boundary.toml","config.toml","Manifest.toml")):
        raise ValueError("Unmatched run setup")
    a,b = (snapshot(run,0) for run in (base,trial))
    n = support_join(trial,a.state["m"])
    if not n or support_join(base,a.state["m"]) or n!=support_join(trial,b.state["m"]):
        raise ValueError("Missing or moved matching face")
    if a.state["r"]!=b.state["r"] or a.state["E"]!=b.state["E"]:
        raise ValueError("Changed mesh or CMB")
    for key in a.state:
        # H2 populations are nonlocal and must be recalculated everywhere.
        if key=="h2_pops":
            continue
        face = key in ("r","m","w","u","F") or key.startswith("F_")
        width,rem = divmod(len(a.state[key]),len(a.mass)+int(face))
        if rem or not width or a.state[key][n*width:]!=b.state[key][n*width:]:
            raise ValueError("Changed exterior "+key)
    return n


def summary(root,step,n):
    snap = snapshot(root,step)
    halo = tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    check_gravity(snap,halo)
    f,s,t = snap.frame,snap.state,snap.initial
    force = through_radius(snap,n)
    def pressure(i):
        return f["mom_pressure"][i-1]/abs(f["mom_gravity"][i-1])
    kinetic = math.fsum(0.25*(snap.mass[i-1]+snap.mass[i])*(s["u"][i]-t["u"][i])**2
                        for i in range(1,n+1))
    # Magnitude of the convective heating rate per gram.
    heating = f["cv_heat"][:n]
    if not all(map(math.isfinite,heating)):
        raise ValueError("Missing convective heating rates")
    return dict(step=step,time_s=snap.time,face=n,r_pc=s["r"][n]/PC_CM,
                gas_msun=force["mass_g"]/M_SUN,central_density=s["rho"][0],central_T=s["T"][0],
                support=force["pressure"],net=force["net"],abs_net=force["net_absolute"],
                velocity_change_energy=kinetic,inward_pressure=sum(pressure(i)<0 for i in range(1,n+1)),
                zero_pressure=sum(pressure(i)==0 for i in range(1,n+1)),
                peak_abs_conv=max(map(abs,heating)),max_w=max(s["w"][:n+1]),
                peak_heat_shell=1+max(range(n),key=lambda i:abs(heating[i])) if any(heating) else None,
                peak_change_K=max(abs(a-b) for a,b in zip(s["T"][:n],t["T"][:n])),
                first_u=s["u"][1],first_support=pressure(1),
                T83=s["T"][82],T84=s["T"][83],support83=pressure(83),w83=s["w"][83])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    p.add_argument("trial",type=Path)
    p.add_argument("steps",nargs="+",help="Shared step or ORIGINAL/FITTED steps at one physical time")
    args = p.parse_args()
    n = validate(args.base,args.trial)
    if n<84:
        p.error("Expected the Run 36 shell pair inside the match")
    data = []
    for step in args.steps:
        indices = step.split("/")
        pair = [dict(role=role,**summary(root,int(index),n)) for (role,root),index in
                zip((("original",args.base),("fitted",args.trial)),
                    indices*2 if len(indices)==1 else indices,strict=True)]
        if pair[0]["time_s"]!=pair[1]["time_s"]:
            raise ValueError("Unequal checkpoint times")
        data.extend(pair)
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
