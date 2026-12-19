"""Resolve the change in H₂ luminosity by shell on a shared Eulerian grid.

Add --report NEW_DIR for forces, regional moments, powers and line profiles.
The same-grid report also includes field differences. For --nested the
trial must subdivide the reference shells. Compare shell integrals on the
original grid, without interpolating fields or matching by shell index.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_centre import L_SUN
from cloud_chemistry import CHANNELS, measure
from cloud_prefix import clock as checkpoint_clock
from compare_cloud_forces import matched, face_rows, verify_gravity, region_rows
from compare_cloud_states import shell_volume, differences


def endpoint(root,step,snap,*,integrals=False,pinned=False):
    ledger = root/"pin" if pinned else root
    with (ledger/"diagnostics.csv").open() as file:
        rec = next((row for row in csv.DictReader(file) if float(row["step"]) == step),None)
    if rec is None:
        raise ValueError(f"Missing diagnostics for step {step}")
    if pinned and float(rec["time_lo_s"]) != snap.time_lo:
        raise ValueError("Inconsistent pinned diagnostic clock")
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
        if integrals:
            yield dict(mass_g=mass,temperature_mass_g_K=mass*c["T_K"],
                       hydrogen=volume*c["nH_tot"],molecules=volume*c["nH_tot"]*c["xH2"]/2,
                       line_erg_s=power, gas_loss_erg_s=f["h2_line_net"][i]*volume,
                       **{k+"_molecules_s":volume*c[k] for k in (*CHANNELS,"net")})
            continue
        yield dict(mass_g=mass,rho=c["rho"],T_K=c["T_K"],xH2=c["xH2"],
                   neutral=c["neutral"],hm=c["hm"],net=c["net"],
                   dt_over_chem=c["dt_over_chem"],line_erg_s=power,
                   gas_loss_erg_s=f["h2_line_net"][i]*volume,outer_erg_s=outer)
    escaped = float(rec["h2_escape"])
    if not math.isfinite(escaped) or abs(total-escaped) > tol*gross:
        raise ValueError("Surface H₂ luminosity mismatch")


def compare(base,first,trial,second,*,vary_diffusion=False,nested=False):
    pair = matched(base,first,trial,second,vary_diffusion=vary_diffusion)
    return line_rows(pair,base,first,trial,second,nested=nested)


def combine(shells):
    """Sum extensive quantities before taking any ratios."""
    values = {k:math.fsum(s[k] for s in shells) for k in shells[0]}
    if not all(map(math.isfinite,values.values())) or min(values["mass_g"],values["hydrogen"])<=0:
        raise ValueError("Invalid shell integrals")
    values["T_mass_K"] = values.pop("temperature_mass_g_K")/values["mass_g"]
    values["xH2"] = 2*values["molecules"]/values["hydrogen"]
    return values


def nested_rows(pair,base,first,trial,second):
    a,b,indices = pair
    if a.config!=b.config or len(a.mass)>=len(b.mass):
        raise ValueError("Require a refined grid with identical controls")
    # Exhaust both iterators, including their final surface luminosity checks.
    coarse = list(endpoint(base,first,a,integrals=True))
    fine = list(endpoint(trial,second,b,integrals=True))
    rows = []
    for i,(lo,hi) in enumerate(zip(indices,indices[1:]),1):
        x = combine(coarse[i-1:i])
        y = combine(fine[lo:hi])
        rows.append(dict(time_s=a.time,step=first,trial_step=second,shell=i,
                         trial_first=lo+1,trial_last=hi,inner_cm=a.state["r"][i-1],
                         radius_cm=a.state["r"][i],delta_erg_s=y["line_erg_s"]-x["line_erg_s"],
                         **x,**{"trial_"+k:v for k,v in y.items()}))
    return rows


def line_rows(pair,base,first,trial,second,*,nested=False):
    if nested:
        return nested_rows(pair,base,first,trial,second)
    a,b,_ = pair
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


def write_table(stream,rows):
    writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


def report(out,base,first,trial,second,*,vary_diffusion=False,nested=False):
    if any(root.resolve() in (out.resolve(),*out.resolve().parents) for root in (base,trial)):
        raise ValueError("Write the comparison outside both runs")
    if out.exists():
        raise FileExistsError(out)
    pair = matched(base,first,trial,second,vary_diffusion=vary_diffusion)
    a,b,_ = pair
    if a.state.keys() != b.state.keys():
        raise ValueError("Different checkpoint fields")
    verify_gravity(base,pair)
    # Complete all physics checks before creating any result files.
    tables = dict(lines=line_rows(pair,base,first,trial,second,nested=nested),
                  forces=list(face_rows(pair,first,second)),
                  regions=list(region_rows(pair,first,second)),
                  powers=list(region_rows(pair,first,second,heat=True)))
    if not nested:
        tables["states"] = [differences(a.time,k,v,b.state[k]) for k,v in a.state.items()]
    out.mkdir()
    for name,rows in tables.items():
        with (out/(name+".csv")).open("x") as stream:
            write_table(stream,rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report",type=Path)
    control = parser.add_mutually_exclusive_group()
    control.add_argument("--vary-diffusion",action="store_true")
    control.add_argument("--nested",action="store_true")
    parser.add_argument("base",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("trial",type=Path)
    parser.add_argument("second",type=int)
    options = vars(parser.parse_args())
    out = options.pop("report")
    if out is None:
        write_table(sys.stdout,compare(**options))
    else:
        report(out,**options)
