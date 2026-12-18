"""Verify Run 99 as a numerical experiment, separate from an identical-solver restart."""
import argparse
from fractions import Fraction
import json
from math import fsum, pi
from pathlib import Path
import subprocess
import tomllib

from check_hot_ledger import density_change
from check_thermal_grid import lw_history
from cloud_prefix import clock_after, file_digest, pinned_provenance
from cloud_slice import _copy_interval
from cloud_spectrum import check, checkpoint
from compare_cloud_states import checkpoint_config, read
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp

FIRST = 1059
REVISION = "d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb"


def join(parent, run):
    meta = json.loads((run/"provenance.json").read_text())
    check(meta["git"]==REVISION and meta["args"][0]=="branch"
          and meta["parent_provenance_sha256"]==file_digest(parent/"provenance.json"),
          "Unexpected solver or parent")
    record = meta["parent"]
    name = f"ck_{FIRST:09d}.h5"
    check(record["file"]==name and record["step"]==FIRST and
          record["sha256"]==file_digest(checkpoint(parent,FIRST)), "Parent checkpoint changed")
    for key in ("boundary.toml","Manifest.toml"):
        check(file_digest(run/key)==file_digest(parent/key),"Changed environment or boundary")
    ref, child = checkpoint(parent,FIRST), checkpoint(run,FIRST)
    c,t,v = read(ref,precise=True)
    d,u,x = read(child,precise=True)
    cfg = checkpoint_config(c)
    check(cfg==tomllib.loads((parent/"config.toml").read_text()),"Parent configuration changed")
    for section, key in (("radiation","compensated_exchange"),("hydro","compensated_density")):
        check(cfg[section].get(key,False) is False,"Unexpected existing remainder storage")
        cfg[section][key] = True
    check(checkpoint_config(d)==cfg==tomllib.loads((run/"config.toml").read_text())
          and t==u,"Changed clock or other configuration")
    check(not any(x.pop("rho_lo")),"New density remainder is nonzero")
    low = x.pop("radiation_lo")
    width = cfg["radiation"]["ngroups"]
    check(low[::width]==v["ir_lo"] and all(not y for i,y in enumerate(low) if i%width),
          "Radiation remainders changed")
    check(v==x,"Changed physical fields")
    for group in ("/state/ir_history","/controller","/meta"):
        subprocess.run(["h5diff","-q",ref,child,group,group],check=True)
    return cfg, d, t, x


def capture(parent, run, dest, last):
    join(parent,run)
    check(not (run/"changes.patch").read_bytes(),"Uncommitted solver changes")
    for key in ("config.toml","boundary.toml",f"ck/ck_{FIRST:09d}.h5"):
        check(file_digest(parent/key)==file_digest(run/"parent"/key),"Missing pinned parent")
    _copy_interval(run,FIRST,last,dest,FIRST,parent)


def report(parent, run, out, last):
    pinned_provenance(parent,parent/"pin/prefix.sha256",[FIRST])
    pinned_provenance(run,run/"pin/prefix.sha256",range(FIRST,last+1))
    cfg, config, clock, a = join(parent,run)
    bc = tomllib.loads((run/"boundary.toml").read_text())
    inflow = -(4*pi*a["r"][-1]**2)*bc["u_outer"]*bc["rho_outer"]
    check(inflow>0 and bc["outer_kind"]=="inflow" and bc["inner_kind"]=="wall","Bad boundary")
    pin = run/"pin"
    steps = reference_window(pin,FIRST,last,slice_clock=clock)
    diag = list(records(pin/"diagnostics.csv"))
    check(len(diag)==len(steps)+1 and stamp(diag[0],"time")==clock,"Wrong sample count or branch clock")
    history = []
    for r,s in zip(steps,diag[1:],strict=True):
        step, dt = int(r["step"]), float(r["dt_s"])
        current, epoch, b = read(checkpoint(run,step),precise=True)
        check(current==config and b["r"]==a["r"] and b["u"][-1]==bc["u_outer"]
              and epoch==clock_after(clock,dt)==stamp(r,"time")==stamp(s,"time"),"Stage, epoch or grid mismatch")
        check(min(b["rho"])>0 and min(b["T"])>0 and min(b["E"])>=0 and
              b["T"][0]==float(s["T_c"]) and float(s["step"])==step,"Unphysical or stale sample")
        stored = density_change(a,b)
        received = Fraction(dt)*Fraction(inflow)
        history.append(dict(step=step,dt_s=dt,T_c=b["T"][0],rho_c=b["rho"][0],xH2_c=b["x_chem_2"][0],
                            M_surface=s["M_surface"],R_surface=s["R_surface"],L_nuc=s["L_nuc"],
                            mass_gap_g=float(stored-received),inflow_g=float(received),
                            gmres=r["gmres"],error=r["error_estimate"],imbalance=r["imbalance"]))
        clock, a = epoch, b
    work = summary("run99",steps)
    work.update(mass_gap_g=fsum(s["mass_gap_g"] for s in history),inflow_g=fsum(s["inflow_g"] for s in history))
    out.mkdir()
    save(out/"history.csv",history)
    save(out/"cost.csv",[work])
    save(out/"lw.csv",lw_history(run,"run99",steps,start=checkpoint(run,FIRST)))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("run",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("--capture",type=Path)
    args = parser.parse_args()
    if args.capture:
        capture(args.parent,args.run,args.capture,args.last)
    report(args.parent,args.capture or args.run,args.out,args.last)
