"""Compare verified ABN02 histories at common clocks and fixed radii.

Each input holds a cloud_prefix record under pin/ and the checkpoint
subset returned by required(). A partial timestep is used only for
linear interpolation of endpoint observables. Cost rows cover complete
accepted steps including all rejected proposals.
"""
from bisect import bisect_left
from csv import DictReader
from fractions import Fraction
from math import fsum
import tomllib

from cloud_centre import M_SUN
from cloud_prefix import STAGES, pinned_provenance, recorded_span, valid_advance
from compare_cloud_states import read, shell_volume, checkpoint_config


def clock(r):
    return float(r["time_s"]),float(r["time_lo_s"])


def time(r):
    hi,lo = clock(r)
    return Fraction(hi)+Fraction(lo)


def history(pin):
    start,end = recorded_span(pin,1)
    def rows(file):
        with (pin/(file+".csv")).open() as f:
            return list(DictReader(f))
    states = rows("diagnostics")
    costs = rows("solver")
    budgets = rows("conservation")
    stages = iter(rows("h2_stages"))
    if len(states)!=end-start+1 or float(states[0]["step"])!=start:
        raise ValueError("Unpaired initial state")
    for k,(prev,s,c,e) in enumerate(zip(states[:-1],states[1:],costs,budgets,strict=True),start+1):
        dt = float(c["dt_s"])
        if not (float(s["step"])==int(c["step"])==int(e["step"])==k and
                dt==float(s["dt_s"]) and clock(s)==clock(c) and
                valid_advance(clock(prev),clock(s),dt)):
            raise ValueError(f"Invalid clock at {k}")
        accepted = 0
        for label in STAGES[c["mode"]]:
            stage = next(stages)
            if int(stage["step"])!=k or stage["stage"]!=label:
                raise ValueError("Mismatched accepted stage")
            accepted += int(stage["gmres"])
        if not 0<=accepted<=int(c["gmres"]):
            raise ValueError("Inconsistent Krylov counts")
        c["accepted"] = accepted
        c["escape"] = float(e["h2_escaped_erg"])
        c["imbalance"] = float(e["imbalance"])
    if next(stages,None) is not None:
        raise ValueError("Extra stage")
    return states,costs


def bracket(states,target):
    times = [time(r) for r in states]
    if not times[0]<=target<=times[-1]:
        raise ValueError("No common clock")
    i = bisect_left(times,target)
    if times[i]==target:
        return i,i,0.
    return i-1,i,(target-times[i-1])/(times[i]-times[i-1])


def required(states,targets):
    return {int(float(states[i]["step"])) for t in targets for i in bracket(states,t)[:2]}


def work(label,phase,states,costs,lo,hi):
    steps = costs[lo:hi]
    if not steps:
        raise ValueError("Empty cost interval")
    def total(k):
        return sum(int(s[k]) for s in steps)
    wall = fsum(float(s["wall_s"]) for s in steps)
    duration = float(time(states[hi])-time(states[lo]))
    return dict(run=label,phase=phase,first=steps[0]["step"],last=steps[-1]["step"],
                steps=len(steps),physical_s=duration,wall_s=wall,physical_per_wall=duration/wall,
                rejected_newton=total("rejected_newton"),rejected_time=total("rejected_error"),
                newton=total("newton"),gmres=total("gmres"),accepted=total("accepted"),
                other_gmres=total("gmres")-total("accepted"),transfers=total("h2_transfers"),
                escape_erg=fsum(s["escape"] for s in steps),
                imbalance_erg=fsum(s["imbalance"] for s in steps),
                abs_erg=fsum(abs(s["imbalance"]) for s in steps))


def enclosed_mass(state):
    """Cumulative gas mass in solar masses, retaining both density words."""
    # A small mass gain can sit below the spacing of the entire cloud.
    grid=state["r"]
    enclosed=Fraction()
    masses=[]
    for a,b,rho,low in zip(grid[:-1],grid[1:],state["rho"],state["rho_lo"],strict=True):
        enclosed += (Fraction(rho)+Fraction(low))*Fraction(shell_volume(a,b))
        masses.append(enclosed/Fraction(M_SUN))
    return masses


def diagnostic_sample(a,b,w):
    # The reported photosphere is a mesh face. Its luminosity can jump
    # between two smooth flux histories as the selected radius changes.
    def value(k):
        if k=="L_ph" and w and float(a["r_ph"])!=float(b["r_ph"]):
            return None
        x = float(a[k])
        return x+float(w)*(float(b[k])-x)
    return {k:value(k) for k in ("T_c","logn_c","L_ph","h2_escape")}


def sample(root,states,target,grid):
    lo,hi,w = bracket(states,target)
    left,right = (int(float(states[i]["step"])) for i in (lo,hi))
    pinned_provenance(root,root/"pin/prefix.sha256",{left,right})
    cfg = tomllib.loads((root/"config.toml").read_text())
    if cfg["mesh"]["mode"]!="eulerian" or cfg["mesh"]["geometry"]!="spherical":
        raise ValueError("Expected fixed spherical grid")
    def load(k,i):
        header,t,x = read(root/f"ck/ck_{k:09d}.h5",precise=True)
        if (checkpoint_config(header)!=cfg or t!=clock(states[i]) or x["r"]!=grid
                or x["T"][0]!=float(states[i]["T_c"])):
            raise ValueError("Different checkpoint or diagnostic")
        return x,enclosed_mass(x)
    a,ma = load(left,lo)
    b,mb = (a,ma) if left==right else load(right,hi)
    def interp(x,y):
        return x+float(w)*(y-x)
    window = dict(left=left,right=right,right_weight=float(w),width_s=float(time(states[hi])-time(states[lo])))
    fields = diagnostic_sample(states[lo],states[hi],w)
    mass = ma if left==right else [l+w*(r-l) for l,r in zip(ma,mb,strict=True)]
    profiles = [dict(shell=i+1,r_cm=r,mass_msun=float(mass[i]),
                     mass_span_msun=float(abs(mb[i]-ma[i])),
                     **{f:interp(a[f][i],b[f][i]) for f in ("T","rho","x_chem_2")},
                     u_outer=interp(a["u"][i+1],b["u"][i+1]))
                for i,r in enumerate(grid[1:])]
    return dict(**window,**fields),profiles,mass
