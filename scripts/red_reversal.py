"""Locate the first positive radial velocities and follow the red plateau.

python3 -B scripts/red_reversal.py RUN LAST_STEP [--match FIT STEP | --refine TIGHT STEP | --solver TRIAL STEP | --sampling SUBSET STEP | --wave | --settling]

With --continuation DIR, follow a verified exact branch after its parent
checkpoint. LAST_STEP is the absolute step number. Requires h5diff.
With --wave, track outward-moving shell mass and net mass changes
inside a fixed plateau radius. No minimum speed is imposed.
With --settling, include the low clock, H₂ cooling concentration and
local centre-to-neighbour contrasts alongside the wave diagnostics.
With --core, also resolve shell 2 against both neighbours, including
group 1 energy density and convective power from shell 2 to shell 3.
With --z19, measure the initial pressure-fit region or, without a fit,
the mesh interior to the first measured mass radius. Outflow is present
in the blue input. Report its change and force moments separately.
With --z19 --report-origin, retain and report nonzero saved origin
velocities in old histories. Still require an exact, fixed zero radius
and initially stationary centre. All sums use the recorded velocities.
With --match, compare complete, verified histories at all common
two-component clocks, including the requested endpoint. A change in
the outer inflow density is part of the reconstruction. With --refine,
require the same initial gas and boundary, allowing only lower solver
time tolerance in the second run.
With --solver, compare integrated-density runs with the same configuration,
dependencies, boundary and initial fields, allowing different solver sources.
With --sampling, allow omission of interior panel A vertices after the
plateau, including the resulting change of the outer inflow density.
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
from abn02_initial import support_join
from compare_cloud_forces import snapshot, through_radius
from compare_cloud_states import check_control
from cloud_prefix import collect, continuation_step
from cloud_enthalpy import measure as enthalpy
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


def inner_three(snap):
    """Keep both signed temperature and IR jumps. No assumed cold shell."""
    a,b,c = snap.state["T"][:3]
    x,y,z = snap.state["E_1"][:3]
    if not all(0<v<math.inf for v in (a,b,c,x,y,z)):
        raise ValueError("Invalid central temperature or IR density")
    transfer = enthalpy(snap,2)
    return dict(second_K=b,third_minus_second_K=c-b,ir_second_erg_cm3=y,
                ir_first_minus_second_rel=(x-y)/y,ir_third_minus_second_rel=(z-y)/y,
                conv_23_erg_s=transfer["power_erg_s"],conv_23_error_erg_s=transfer["error_erg_s"],
                conv_23_sign_resolved=int(abs(transfer["power_erg_s"])>transfer["error_erg_s"]))


def blue_motion(snap,k,*,report_origin=False):
    """Eulerian velocity changes from each initial face, including the fit edge."""
    if not 0 < k < len(snap.mass) or snap.initial["r"] != snap.state["r"]:
        raise ValueError("Need a fixed grid and an interior face")
    change = [u-v for u,v in zip(snap.state["u"],snap.initial["u"],strict=True)]
    if (not all(map(math.isfinite,change)) or snap.state["r"][0] != 0
            or snap.initial["u"][0] != 0 or (not report_origin and change[0] != 0)):
        raise ValueError("Invalid velocity change or moving origin")
    peak = max(range(1,k+1),key=lambda j:abs(change[j]))
    # Split each shell mass equally over its faces. This is a measure
    # of velocity change, not a difference of kinetic energies.
    energy = math.fsum(snap.mass[j]*(change[j]**2+change[j+1]**2)/4 for j in range(k))
    force = through_radius(snap,k)
    row = dict(core_edge_face=k,peak_change_face=peak if change[peak] else None,peak_du_cm_s=change[peak],
                core_du_erg=energy,core_pressure_over_gravity=force["pressure"],
                core_net_over_gravity=force["net"],core_abs_net_over_gravity=force["net_absolute"])
    if report_origin:
        row.update(origin_u_cm_s=snap.state["u"][0],first_face_u_cm_s=snap.state["u"][1])
    return row


def history(root,last,*,with_wave=False,settling=False,core=False,continuation=None,z19=False,
            report_origin=False):
    if last < 0:
        raise ValueError("Negative last step")
    settling = settling or core
    path = source_profile(root,red=not z19)
    # The second red vertex is the outer edge of the flat part of panel A.
    radius = 10**(samples(path,"M_r")[0][0] if z19 else samples(path,"n_r")[1][0])*PC_CM
    join = last if continuation is None else continuation_step(root,continuation)
    if join>last:
        raise ValueError("Requested stop precedes continuation")
    for step in range(last+1):
        snap = (snapshot(root,step) if step<=join else
                snapshot(continuation,step,initial_root=root))
        if step==0 and z19:
            fit = support_join(root,snap.state["m"])
            if fit:
                radius = snap.state["r"][fit]
        row = measure(step,snap,radius)
        if with_wave or settling or z19:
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
        if core:
            row.update(inner_three(snap))
        if z19:
            row = {name.replace("plateau_","core_"):value for name,value in row.items()}
            row.update(blue_motion(snap,k,report_origin=report_origin))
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


def check_sampling(roots,paths):
    """Only the sampling of the declining part of panel A may differ."""
    def inputs(root,path):
        files = json.loads((root/"provenance.json").read_bytes())["files"]
        del files["data/abn02_red_fig2.csv"]
        with path.open() as f:
            other = [r for r in csv.reader(line for line in f if not line.startswith("#"))
                     if r and r[0]!="n_r"]
        return files,other,samples(path,"n_r")
    (files,other,a),(sources,rest,b) = map(inputs,roots,paths)
    if files!=sources or other!=rest:
        raise ValueError("Changed input outside panel A")
    if (len(b)<3 or a[:2]!=b[:2] or a[-1]!=b[-1] or
            not set(b)<set(a) or any(p[0]>=q[0] for p,q in zip(b,b[1:]))):
        raise ValueError("Expected a subset retaining the plateau and outer endpoint")


def matched(base,last,fit,end,*,vary="density"):
    labels = {"density":("mass","density"), "tolerance":("baseline","refined"),
              "solver":("control","trial"), "sampling":("original","subset")}[vary]
    paths = [source_profile(root,red=True) for root in (base,fit)]
    if vary=="sampling":
        check_sampling((base,fit),paths)
    elif paths[0].read_bytes()!=paths[1].read_bytes():
        raise ValueError("Different red source data")
    reconstruction = vary in ("density","sampling")
    radius = 10**samples(paths[0],"n_r")[1][0]*PC_CM
    outer, revisions = [], []
    for root,expect in ((base,vary!="density"),(fit,True)):
        meta = json.loads((root/"provenance.json").read_text())
        if vary=="tolerance":
            revisions.append((meta["git"],(root/"changes.patch").read_bytes(),
                              (root/"Manifest.toml").read_bytes()))
        if ("--red-density" in meta["args"])!=expect:
            raise ValueError("Unexpected initial density prescription")
        bc = tomllib.loads((root/"boundary.toml").read_text())
        if reconstruction:
            del bc["rho_outer"]
        outer.append(bc)
    if outer[0]!=outer[1]:
        raise ValueError("Unexpected boundary change")
    if vary=="tolerance" and revisions[0]!=revisions[1]:
        raise ValueError("Different solver source or dependencies")
    if vary in ("solver","sampling") and (base/"Manifest.toml").read_bytes()!=(fit/"Manifest.toml").read_bytes():
        raise ValueError("Different dependencies")
    a,b = timeline(collect(base,last)),timeline(collect(fit,end))
    for key in common_clocks(a,b):
        reference = snapshot(base,a[key][0])
        trial = snapshot(fit,b[key][0])
        if reference.state["r"]!=trial.state["r"]:
            raise ValueError("Changed grid")
        if vary=="tolerance":
            check_control(reference.config,trial.config)
        elif reference.config!=trial.config:
            raise ValueError("Changed configuration")
        if not reconstruction and key==(0.,0.) and reference.state!=trial.state:
            raise ValueError("Different initial states")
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
    mode.add_argument("--core",action="store_true")
    mode.add_argument("--wave",action="store_true")
    mode.add_argument("--match",nargs=2,metavar=("FIT","FIT_STEP"))
    mode.add_argument("--refine",nargs=2,metavar=("TIGHT","TIGHT_STEP"))
    mode.add_argument("--solver",nargs=2,metavar=("TRIAL","TRIAL_STEP"))
    mode.add_argument("--sampling",nargs=2,metavar=("SUBSET","SUBSET_STEP"))
    parser.add_argument("--continuation",type=Path)
    parser.add_argument("--z19",action="store_true")
    parser.add_argument("--report-origin",action="store_true")
    args = parser.parse_args()
    if args.report_origin and not args.z19:
        parser.error("--report-origin requires --z19")
    comparisons = (("density",args.match),("tolerance",args.refine),
                   ("solver",args.solver),("sampling",args.sampling))
    vary,pair = next(((name,p) for name,p in comparisons if p), (None,None))
    if args.continuation and pair:
        parser.error("Use a continuation with the single history diagnostics")
    if pair and args.z19:
        parser.error("Matching only supports red profiles")
    rows = list(matched(args.root,args.last,Path(pair[0]),int(pair[1]),vary=vary)
                if pair else history(args.root,args.last,with_wave=args.wave,settling=args.settling,
                                     core=args.core,continuation=args.continuation,z19=args.z19,
                                     report_origin=args.report_origin))
    if args.report_origin:
        moved = [r for r in rows if r["origin_u_cm_s"] != 0]
        if moved:
            peak = max(abs(r["origin_u_cm_s"]) for r in moved)
            print(f"Nonzero origin velocities in {len(moved)} frames, max |u| = {peak} cm/s",file=sys.stderr)
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
