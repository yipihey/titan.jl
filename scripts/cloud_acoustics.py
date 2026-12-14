"""Compare gas evolution, acoustic crossing and first-face momentum in a regular cloud.

python3 -B scripts/cloud_acoustics.py RUN FIRST LAST > acoustics.csv
One row per accepted step, including the change from the preceding checkpoint.
With --peak-change, sample the largest absolute log density change each step.
The selected shell may change. This does not identify a material trajectory.
With --central-flow, compare u/r at the first two positive radii.
"""
import argparse
import csv
import math
from pathlib import Path
import struct
import sys

from cloud_prefix import clock, valid_advance
from compare_cloud_states import checkpoint_config, read, shell_volume
from force_window import frames_for_steps, G, TERMS


def dual_mass(s, face=1):
    r, rho = s["r"], s["rho"]
    if not 1 <= face < len(rho):
        raise ValueError("Expected an interior face")
    return math.fsum(rho[k]*shell_volume(r[k],r[k+1]) for k in (face-1,face))/2


def log_rate(dt, before, after):
    """Signed mean logarithmic rate, zero for unchanged positive values."""
    if not (before>0 and after>0 and dt>0):
        raise ValueError("Expected positive values and elapsed time")
    return math.log1p((after-before)/before)/dt


def sound_speed(f, s, i):
    rho, T = s["rho"][i], s["T"][i]
    # cv_mach uses the mean of the two stored velocities. Even a
    # constrained central velocity can have a finite Newton residual.
    u_avg = (s["u"][i]+s["u"][i+1])/2
    mach = f["cv_mach"][i]
    if not 0<=mach<math.inf:
        raise ValueError("Invalid Mach number")
    for key,val in (("u",u_avg/1e5),("logT",math.log10(T)),("logrho",math.log10(rho))):
        if struct.pack("<f",val)!=struct.pack("<f",f[key][i]):
            raise ValueError("Checkpoint mismatch in "+key)
    if not u_avg and mach:
        raise ValueError("Nonzero Mach number at rest")
    return abs(u_avg)/mach if mach else None


def peak_change(f, prev, s, dt):
    """Select by density change alone, then inspect that same shell."""
    if prev["r"] != s["r"] or len(s["r"]) != len(s["rho"])+1:
        raise ValueError("Expected fixed radial mesh")
    changes = [log_rate(dt,a,b) for a,b in zip(prev["rho"],s["rho"],strict=True)]
    i = max(range(len(changes)),key=lambda j:abs(changes[j]))
    r = s["r"]
    width = r[i+1]-r[i]
    if width <= 0:
        raise ValueError("Invalid shell width")
    cs = sound_speed(f,s,i)
    rho, T = s["rho"][i], s["T"][i]
    a,b = s["u"][i:i+2]
    row = dict(shell=i+1,outer_cm=r[i+1],width_cm=width,rho=rho,T_K=T,
               dlnrho=dt*changes[i],dlnT=dt*log_rate(dt,prev["T"][i],T),
               u_inner_cm_s=a,u_outer_cm_s=b,cs_cm_s=cs,
               dt_over_sound=dt*cs/width if cs else None,
               dt_over_flow=dt*abs((a+b)/2)/width,
               conv_erg_g_s=f["cv_heat"][i],line_loss_erg_g_s=f["h2_line_net"][i]/rho)
    if not all(v is None or math.isfinite(v) for v in row.values()):
        raise ValueError("Nonfinite shell measurement")
    return row


def connected_outward(velocities):
    """Count strictly outward faces from the first positive radius to the first stop."""
    if not all(map(math.isfinite,velocities)):
        raise ValueError("Nonfinite face velocity")
    return next((i for i,u in enumerate(velocities[1:]) if u<=0),len(velocities)-1)


def measure(f, prev, s, dt):
    if prev["r"]!=s["r"] or len(s["rho"])<2 or s["r"][0]!=0:
        raise ValueError("Expected fixed grid with regular central boundary")
    r, v = s["r"][1], s["u"][1]
    rho, T = s["rho"][0], s["T"][0]
    mass = dual_mass(s)
    if mass<=0 or dt<=0:
        raise ValueError("Nonpositive mass or step")
    cs = sound_speed(f,s,0)
    crossing = r/cs if cs else None
    freefall = math.sqrt(3*math.pi/(32*G*rho))
    dT = log_rate(dt,prev["T"][0],T)
    drho = log_rate(dt,prev["rho"][0],rho)
    # In a fixed volume the mass carrying face momentum can change.
    # Compare a step mean against the endpoint, not an integrated closure.
    dp = mass*v-dual_mass(prev)*prev["u"][1]
    terms = {k:f["mom_"+k][0] for k in TERMS}
    gap = math.fsum(terms[k] for k in TERMS[:-1])-terms["net"]
    # Each signed component and the pre-summed total were rounded to
    # Float32 independently. Include half a subnormal spacing per value.
    bound = math.fsum(2**-24*abs(v)+2**-150 for v in terms.values())/(1-2**-24)
    if abs(gap)>bound:
        raise ValueError("Inconsistent saved force components")
    # Count the connected region of strictly outward faces. Use its
    # outermost sample instead of interpolating a stagnation point.
    n = connected_outward(s["u"])
    result = dict(rho=rho,T_K=T,u_origin_cm_s=s["u"][0],u_face_cm_s=v,cs_cm_s=cs,
        outward_faces=n,outer_cm=s["r"][n] if n else None,
        t_sound_s=crossing,t_ff_s=freefall,dt_over_sound=dt/crossing if crossing else None,
        dt_over_ff=dt/freefall,dlnT_s=dT,dlnrho_s=drho,
        dlnT_per_crossing=dT*crossing if crossing else None,
        dlnrho_per_crossing=drho*crossing if crossing else None,
        delta_pressure=terms["pressure"]*mass/(4*math.pi*r*r),
        mean_momentum_rate_per_g=dp/(dt*mass),**terms,
        conv_erg_g_s=f["cv_heat"][0],line_loss_erg_g_s=f["h2_line_net"][0]/rho)
    if not all(x is None or math.isfinite(x) for x in result.values()):
        raise ValueError("Nonfinite acoustic measurement")
    return result


def central_kinematics(prev, s):
    """For locally homologous collapse both signed u/r values agree."""
    r1, r2 = s["r"][1:3]
    if not 0 < r1 < r2:
        raise ValueError("Expected increasing central radii")
    u1, u2 = s["u"][1:3]
    q1, q2 = u1/r1, u2/r2
    scale = max(abs(q1), abs(q2))
    # Exclude the constrained central velocity. A speed change or a
    # transition to rest does not by itself reverse a face's direction.
    flips = sum((x < 0 < y or y < 0 < x)
                for x,y in zip(prev["u"][1:], s["u"][1:], strict=True))
    return dict(r1_cm=r1, r2_cm=r2, u1_cm_s=u1, u2_cm_s=u2,
               du1_cm_s=u1-prev["u"][1], q1_per_s=q1, q2_per_s=q2,
               relative_gap=abs(q1-q2)/scale if scale else None,
               reversing_faces=flips,
               T1_K=s["T"][0], T2_K=s["T"][1], dT1_K=s["T"][0]-prev["T"][0],
               rho1=s["rho"][0], rho2=s["rho"][1])


def central_flow(f, prev, s, dt):
    flow = central_kinematics(prev,s)
    a = measure(f, prev, s, dt)
    row = dict(**flow,
               dt_over_sound=a["dt_over_sound"], pressure=a["pressure"],
               gravity=a["gravity"], net=a["net"], conv_erg_g_s=a["conv_erg_g_s"])
    if not all(v is None or math.isfinite(v) for v in row.values()):
        raise ValueError("Nonfinite central flow")
    return row


def fixed_steps(root,first,last):
    if not 1<=first<=last:
        raise ValueError("Expected a positive step interval")
    with (root/"export/perf.csv").open() as perf:
        precise = "time_lo_s" in next(csv.reader(perf))
    def load(k):
        path = root/"ck"/f"ck_{k:09d}.h5"
        step,time,dt,lo = clock(path,precise=True) if precise else (*clock(path),0.)
        cfg,t,s = read(path)
        if step!=k or time!=t or not math.isfinite(t) or time+lo!=time:
            raise ValueError("Mismatched checkpoint")
        return cfg,time,lo,dt,s
    cfg,t,lo,_,prev = load(first-1)
    mesh = checkpoint_config(cfg)["mesh"]
    if not (mesh["mode"]=="eulerian" and mesh["geometry"]=="spherical" and mesh["regular_centre"]):
        raise ValueError("Expected regular spherical Eulerian grid")
    for f,row in frames_for_steps(root,first,last):
        k = int(row["step"])
        saved,stop,tail,dt,s = load(k)
        advance = valid_advance((t,lo),(stop,tail),dt) if precise else t<stop==t+dt
        if (cfg!=saved or not 0<dt<math.inf or dt!=float(row["dt_s"]) or
                stop!=float(row["t_s"]) or tail!=float(row.get("time_lo_s",0)) or not advance):
            raise ValueError("Inconsistent checkpoint or step clock")
        if s["r"] != prev["r"]:
            raise ValueError("Unexpected grid change")
        yield k,t,stop,dt,prev,s,f
        t,lo,prev = stop,tail,s


def history(root,first,last,*,sample=measure):
    for k,_,stop,dt,prev,s,f in fixed_steps(root,first,last):
        yield dict(step=k,time_s=stop,dt_s=dt,**sample(f,prev,s,dt))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--peak-change", dest="sample", action="store_const", const=peak_change)
    modes.add_argument("--central-flow", dest="sample", action="store_const", const=central_flow)
    parser.set_defaults(sample=measure)
    parser.add_argument("root",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("last",type=int)
    args = parser.parse_args()
    rows = list(history(args.root,args.first,args.last,sample=args.sample))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
