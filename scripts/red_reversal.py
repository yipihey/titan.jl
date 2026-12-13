"""Locate the first positive radial velocities and follow the red plateau.

python3 -B scripts/red_reversal.py RUN LAST_STEP [--match FIT STEP | --refine TIGHT STEP | --wave | --settling]

With --continuation DIR, follow a verified exact branch after its parent
checkpoint. LAST_STEP is the absolute step number. Requires h5diff.
With --wave, track outward-moving shell mass and net mass changes
inside a fixed plateau radius. No minimum speed is imposed.
With --settling, include the low clock, H₂ cooling concentration and
local centre-to-neighbour contrasts alongside the wave diagnostics.
With --match, compare complete, verified histories at all common
two-component clocks, including the requested endpoint. A change in
the outer inflow density is part of the reconstruction. With --refine,
require the same initial gas and boundary, allowing only lower solver
time tolerance in the second run.
"""
import argparse
import csv
from decimal import Decimal
import json
import subprocess
import math
from pathlib import Path
import sys
import tomllib
from abn02_density import PC_CM, M_SUN, samples, source_profile
from compare_cloud_forces import snapshot
from compare_cloud_states import check_control
from cloud_prefix import collect, file_digest
from red_profile import cooling_peak


def wave(snap,k):
    """Shell speeds follow the explorer and the EOS Mach diagnostic."""
    mass = snap.mass
    u = snap.state["u"]
    mach = snap.frame["cv_mach"]
    if len(u)!=len(mass)+1 or len(mach)!=len(mass) or not 0<k<len(mass):
        raise ValueError("Invalid shell or plateau dimensions")
    if not all(0<=x<math.inf for x in mach):
        raise ValueError("Missing shell Mach number")
    speed = [(a+b)/2 for a,b in zip(u,u[1:])]
    if not all(map(math.isfinite,speed)):
        raise ValueError("Nonfinite shell velocity")
    positive = [i for i,x in enumerate(speed) if x>0]
    inside = [i for i in positive if i<k]
    plateau = math.fsum(mass[:k])
    outward = math.fsum(mass[i] for i in inside)
    energy = math.fsum(mass[i]*speed[i]**2 for i in inside)/2
    return dict(plateau_msun=plateau/M_SUN,plateau_out_msun=outward/M_SUN,
                exterior_out_msun=math.fsum(mass[i] for i in positive if i>=k)/M_SUN,
                plateau_out_erg=energy,plateau_out_rms_km_s=math.sqrt(2*energy/plateau)/1e5,
                plateau_out_max_mach=max((mach[i] for i in inside),default=0.),
                edge_u_km_s=u[k]/1e5)


def contrasts(snap):
    """Signed centre excess, normalized by shell two at the same time."""
    state = snap.state
    result = {}
    for key in ("rho","T","x_chem_2"):
        a,b = state[key][:2]
        if not (0<a<math.inf and 0<b<math.inf):
            raise ValueError(f"Invalid {key} in central red gas")
        result[key+"_excess"] = (a-b)/b
    return result


def continuation_step(root,child):
    """Require identical solver, inputs and all checkpoint datasets at the join."""
    parent = json.loads((root/"provenance.json").read_text())
    meta = json.loads((child/"provenance.json").read_text())
    if (meta["args"][0]!="branch" or
            meta["parent_provenance_sha256"]!=file_digest(root/"provenance.json") or
            any(meta[k]!=parent[k] for k in ("git","files"))):
        raise ValueError("Different parent or solver")
    for name in ("config.toml","boundary.toml","Manifest.toml","changes.patch"):
        if file_digest(root/name)!=file_digest(child/name):
            raise ValueError(f"Different continuation input {name}")
    record = meta["parent"]
    step = record["step"]
    name = f"ck_{step:09d}.h5"
    if step<0 or record["file"]!=name or any(
            file_digest(base/"ck"/name)!=record["sha256"] for base in (root,child/"parent")):
        raise ValueError("Changed parent checkpoint")
    # Writing the HDF5 container again can change timestamps. Check every
    # dataset and attribute including angular history and controller state.
    if subprocess.run(["h5diff","-q",root/"ck"/name,child/"ck"/name]).returncode:
        raise ValueError("Continuation checkpoint differs from its parent")
    return step


def history(root,last,*,with_wave=False,settling=False,continuation=None):
    # The second vertex is the outer edge of the flat part of panel A.
    radius = 10**samples(source_profile(root,red=True),"n_r")[1][0]*PC_CM
    join = last if continuation is None else continuation_step(root,continuation)
    if join>last:
        raise ValueError("Requested stop precedes continuation")
    for step in range(last+1):
        snap = (snapshot(root,step) if step<=join else
                snapshot(continuation,step,initial_root=root))
        row = measure(step,snap,radius)
        if with_wave or settling:
            if step==0:
                grid = snap.state["r"]
                k = max(i for i,r in enumerate(grid) if r<=radius)
            if snap.state["r"]!=grid:
                raise ValueError("Wave diagnostic needs a fixed grid")
            stats = wave(snap,k)
            if step==0:
                initial = stats["plateau_msun"]
            row.update(stats,edge_pc=grid[k]/PC_CM,net_gain_msun=stats["plateau_msun"]-initial)
        if settling:
            row.update(time_lo_s=snap.time_lo,**contrasts(snap),**cooling_peak(snap))
        yield row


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


def matched(base,last,fit,end,*,refine=False):
    paths = [source_profile(root,red=True) for root in (base,fit)]
    if paths[0].read_bytes()!=paths[1].read_bytes():
        raise ValueError("Different red source data")
    radius = 10**samples(paths[0],"n_r")[1][0]*PC_CM
    outer, revisions = [], []
    for root,expect in ((base,refine),(fit,True)):
        meta = json.loads((root/"provenance.json").read_text())
        if refine:
            revisions.append((meta["git"],(root/"changes.patch").read_bytes(),
                              (root/"Manifest.toml").read_bytes()))
        if ("--red-density" in meta["args"])!=expect:
            raise ValueError("Unexpected initial density prescription")
        bc = tomllib.loads((root/"boundary.toml").read_text())
        if not refine:
            del bc["rho_outer"]
        outer.append(bc)
    if outer[0]!=outer[1]:
        raise ValueError("Unexpected boundary change")
    if refine and revisions[0]!=revisions[1]:
        raise ValueError("Different solver source or dependencies")
    a,b = timeline(collect(base,last)),timeline(collect(fit,end))
    for key in common_clocks(a,b):
        reference = snapshot(base,a[key][0])
        trial = snapshot(fit,b[key][0])
        if reference.state["r"]!=trial.state["r"]:
            raise ValueError("Changed grid")
        if refine:
            check_control(reference.config,trial.config)
            if key==(0.,0.) and reference.state!=trial.state:
                raise ValueError("Different initial states")
        elif reference.config!=trial.config:
            raise ValueError("Changed configuration")
        labels = ("baseline","refined") if refine else ("mass","density")
        for label,snap,(step,escape,error) in zip(labels,(reference,trial),(a[key],b[key]),strict=True):
            if (snap.time,snap.time_lo)!=key:
                raise ValueError("Checkpoint clock mismatch")
            yield dict(profile=label,**measure(step,snap,radius),time_lo_s=key[1],
                       **cooling_peak(snap),escaped_erg=escape,imbalance_erg=error)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("last",type=int)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--settling",action="store_true")
    mode.add_argument("--wave",action="store_true")
    mode.add_argument("--match",nargs=2,metavar=("FIT","FIT_STEP"))
    mode.add_argument("--refine",nargs=2,metavar=("TIGHT","TIGHT_STEP"))
    parser.add_argument("--continuation",type=Path)
    args = parser.parse_args()
    if args.continuation and (args.match or args.refine):
        parser.error("Use a continuation with the single history diagnostics")
    pair = args.match or args.refine
    rows = list(matched(args.root,args.last,Path(pair[0]),int(pair[1]),refine=bool(args.refine))
                if pair else history(args.root,args.last,with_wave=args.wave,settling=args.settling,continuation=args.continuation))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
