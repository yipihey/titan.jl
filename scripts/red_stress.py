"""Separate the radiation and gas terms in the central buoyancy gradient.

python3 -B scripts/red_stress.py RUN FACES_CSV FACE > stress.csv
Use the pressure and ambient output from cloud_contrast.jl. Face k is
between one-based shells k and k+1. The gas-only slope is a diagnostic.
"""
import csv
import math
from pathlib import Path
import sys

from compare_cloud_forces import snapshot


def gradient(row):
    """Split Δln P exactly via the logarithmic mean of total pressure."""
    a,b = row["ambient_inner"],row["ambient_outer"]
    p,q = row["gas_inner"],row["gas_outer"]
    gamma = row["gamma"]
    if not all(0<x<math.inf for x in (a,b,p,q,gamma)):
        raise ValueError("Expected positive pressures and adiabatic index")
    weight = (1/a if a==b else math.log1p((b-a)/a)/(b-a))/gamma
    gas = -(q-p)*weight
    radiation = -math.fsum([b,-a,p,-q])*weight
    d = row["dlnrho"]
    return dict(dlnrho=d,gas_term=gas,radiation_term=radiation,drive=d+gas+radiation,
                gas_only=d-math.log(q/p)/gamma)


def stress(snap,row,k):
    i,j = k-1,k
    s,f = snap.state,snap.frame
    r = s["r"]
    cfg = snap.config["radiation"]
    if (row["time_s"]!=snap.time or r[k]!=row["r_cm"] or
        s["T"][i]!=row["T_inner"] or s["T"][j]!=row["T_outer"]):
        raise ValueError("Unmatched endpoint")
    # The published Eddington factors are Float32. Use the replayed
    # total pressure for the drive and keep this group estimate separate.
    e = s["E_1"]
    dE = e[j]-e[i]
    df = f["f_1"][j]-f["f_1"][i]
    dp_E = (f["f_1"][i]+f["f_1"][j])*dE/2
    dp_f = (e[i]+e[j])*df/2
    tau = math.fsum(s["rho"][n]*10**f["logkap_1"][n]*(r[n+1]-r[n]) for n in (i,j))/2
    t = gradient(row)
    data = dict(step=int(row["step"]),time_s=snap.time,time_lo_s=snap.time_lo,face=k,
                delta_T_K=s["T"][j]-s["T"][i],**t,
                ambient_jump=row["ambient_outer"]-row["ambient_inner"],
                ir_inner=e[i],ir_outer=e[j],ir_f_dE=dp_E,ir_E_df=dp_f,
                ir_tau_pair=tau,tie_lo=cfg["flux_tie_lo"],F_conv=row["flux"])
    if not all(map(math.isfinite,data.values())):
        raise ValueError("Nonfinite stress")
    return data


def history(root,path,k):
    previous = None
    with path.open() as f:
        for record in csv.DictReader(f):
            if int(record["zone"])!=k:
                continue
            step = int(record["step"])
            if previous is not None and step!=previous+1:
                raise ValueError("Missing or repeated face")
            previous = step
            row = {key:float(value) for key,value in record.items()}
            yield stress(snapshot(root,step),row,k)
    if previous is None:
        raise ValueError("Missing requested face")


if __name__=="__main__":
    data = list(history(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
