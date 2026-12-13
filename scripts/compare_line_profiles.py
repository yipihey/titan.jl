"""Resolve the change in H₂ luminosity by shell on a shared Eulerian grid."""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_centre import L_SUN
from cloud_chemistry import measure
from cloud_prefix import clock as checkpoint_clock
from compare_cloud_forces import matched
from compare_cloud_states import shell_volume


def endpoint(root,step,snap):
    with (root/"diagnostics.csv").open() as file:
        rec = next((row for row in csv.DictReader(file) if float(row["step"]) == step),None)
    if rec is None:
        raise ValueError(f"Missing diagnostics for step {step}")
    dt = float(rec["dt_s"])
    expected = checkpoint_clock(root/"ck"/f"ck_{step:09d}.h5")
    if not (0 < dt < math.inf and float(rec["time_s"]) == snap.time and
            (step,snap.time,dt) == expected):
        raise ValueError("Inconsistent diagnostic clock")
    clock = dict(step=step,t_s=snap.time,dt_s=dt)
    s,f = snap.state,snap.frame
    # Roundoff budget for two independent Float32 fields plus a
    # Float64 sum of one product per shell and the volume factors.
    tol = 2**-23 + (len(snap.mass)+8)*sys.float_info.epsilon
    total = gross = 0.
    for i,mass in enumerate(snap.mass):
        c = measure(f,clock,s,i)
        if c["channel_error"] > 2**-23:
            raise ValueError(f"Channel sum mismatch in shell {i+1}")
        volume = shell_volume(s["r"][i],s["r"][i+1])
        power = f["h2_div"][i]*volume
        total += power
        gross += abs(power)
        outer = f["h2_L"][i]*L_SUN
        # Both stored fields are Float32. Bound accumulation by the
        # gross power to allow cancellation between emitting and absorbing cells.
        if not math.isfinite(total+outer) or abs(total-outer) > tol*gross:
            raise ValueError(f"Luminosity divergence mismatch in shell {i+1}")
        yield dict(mass_g=mass,rho=c["rho"],T_K=c["T_K"],xH2=c["xH2"],
                   neutral=c["neutral"],hm=c["hm"],net=c["net"],
                   dt_over_chem=c["dt_over_chem"],line_erg_s=power,
                   gas_loss_erg_s=f["h2_line_net"][i]*volume,outer_erg_s=outer)
    escaped = float(rec["h2_escape"])
    if not math.isfinite(escaped) or abs(total-escaped) > tol*gross:
        raise ValueError("Surface H₂ luminosity mismatch")


def compare(base,first,trial,second,*,vary_diffusion=False):
    a,b,_ = matched(base,first,trial,second,vary_diffusion=vary_diffusion)
    if a.state["r"]!=b.state["r"] or a.initial!=b.initial:
        raise ValueError("Require identical grids and initial state")
    data = []
    pairs = zip(endpoint(base,first,a),endpoint(trial,second,b),strict=True)
    for i,(x,y) in enumerate(pairs,1):
        diff = y["line_erg_s"]-x["line_erg_s"]
        data.append(dict(time_s=a.time,step=first,trial_step=second,shell=i,
                         radius_cm=a.state["r"][i],delta_erg_s=diff,**x,
                         **{"trial_"+k:v for k,v in y.items()}))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vary-diffusion",action="store_true")
    parser.add_argument("base",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("trial",type=Path)
    parser.add_argument("second",type=int)
    data = compare(**vars(parser.parse_args()))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
