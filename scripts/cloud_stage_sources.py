"""Resolve the accepted central H2 tracer source into chemical channels.

Read a cloud_slice archive and a native_central_window --rates replay.
First verify the replay checkpoints with test/check_native_central.py.
"""
import csv
import math
from pathlib import Path
import struct
import sys

from central_h2_budget import GAMMA, B, C2
from cloud_chemistry import CHANNELS, rate
from cloud_prefix import history, pinned_provenance, recorded_span
from compare_cloud_states import read
from force_window import saved_frames


def profile_round(value):
    """Reproduce the binary mantissa and exponent encoding of a rate."""
    fraction,exponent = math.frexp(value)
    rounded, = struct.unpack("<f",struct.pack("<f",fraction))
    return math.ldexp(rounded,exponent)


def read_stage(rows,info,label,profile):
    """Check every shell and retain its LW rate and the full central budget."""
    nz = len(profile["logrho"])
    if not nz:
        raise ValueError("Empty profile")
    lw = []
    worst = 0.
    for i in range(nz):
        row = next(rows,None)
        if (not row or row["stage"]!=label or int(row["shell"])!=i+1 or
                any(row[k]!=info[k] for k in ("step","dt_s","time_s","time_lo_s"))):
            raise ValueError("Missing or out-of-order stage measurement")
        terms = {key:float(row[key]) for key in CHANNELS}
        dm,nH,dx = (float(row[key]) for key in ("dm","nH","dxH2_dt"))
        if not (0<dm<math.inf and 0<nH<math.inf and all(map(math.isfinite,(*terms.values(),dx)))):
            raise ValueError("Invalid material state")
        net = 0.5*nH*dx
        scale = math.fsum(map(abs,terms.values()))
        gap = abs(math.fsum(terms.values())-net)
        if not scale and gap:
            raise ValueError("Nonzero net without reactions")
        worst = max(worst,gap/scale if scale else 0.)
        if label=="endpoint":
            for key,value in dict(terms,net=net).items():
                if profile_round(value)!=rate(profile,key,i):
                    raise ValueError(f"Profile differs at step {row['step']} shell {i+1} channel {key}")
        conversion = dm*(2/nH)
        lw.append((dm,conversion*terms["lw"]))
        if i==0:
            prefix = "tr_" if label=="midpoint" else "end_"
            if dm*dx!=float(info[prefix+"chem_g_s"]):
                raise ValueError("Central chemistry disagrees with the tracer ledger")
            centre = {key:conversion*value for key,value in terms.items()}
            centre["net"] = dm*dx
    return centre,worst,lw


def source_change(dt,mass,mid,end):
    """TR-BDF2 contribution to x per unit final shell mass."""
    return dt*math.fsum((GAMMA*(1+B)*mid,C2*end))/mass


def peak_lw(dt,mid,end,final_x):
    """Avoid cancellation between stages, retaining net LW at each stage."""
    effects = [source_change(dt,mass,abs(a),abs(b))
               for (_,a),(mass,b) in zip(mid,end,strict=True)]
    if not all(0<=x<=1 for x in final_x):
        raise ValueError("Invalid final H2 fraction")
    # A small absolute change can matter in gas with very little H2.
    # Preserve the absolute result even for an empty final inventory.
    relative = [(v/x,k) for k,(v,x) in enumerate(zip(effects,final_x,strict=True),1) if x>0]
    peak,zone = max(relative,key=lambda pair:pair[0],default=(None,None))
    largest = max(effects)
    return dict(lw_max_abs_x=largest,lw_peak_zone=effects.index(largest)+1,
                lw_max_relative=peak,lw_relative_zone=zone,lw_populated=len(relative))


def contributions(root,replay):
    pin = root/"pin"
    first,last = recorded_span(pin,1)
    pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
    with (replay/"central.csv").open() as data:
        central = list(csv.DictReader(data))
    if not central:
        raise ValueError("No central records")
    start,stop = int(central[0]["step"]),int(central[-1]["step"])
    if not first<start<=stop<=last:
        raise ValueError("Replay outside pinned interval")
    solver = history(pin/"solver.csv",((i,None) for i in range(first+1,last+1)))[1]
    with (replay/"rates.csv").open() as data:
        rows = csv.DictReader(data)
        frames = saved_frames(root,start,stop,precise=True)
        for info,(step,clock,profile) in zip(central,frames,strict=True):
            cost = solver[step-first-1]
            if (int(info["step"])!=step or cost["mode"]!="trbdf2" or
                    clock!=(float(info["time_s"]),float(info["time_lo_s"])) or
                    float(info["dt_s"])!=float(cost["dt_s"])):
                raise ValueError("Inconsistent solver clock or mode")
            mid,g1,lw1 = read_stage(rows,info,"midpoint",profile)
            end,g2,lw2 = read_stage(rows,info,"endpoint",profile)
            dt,mass = float(info["dt_s"]),float(info["final_g"])
            if mass!=lw2[0][0]:
                raise ValueError("Final mass disagrees with the tracer ledger")
            terms = {k:source_change(dt,mass,mid[k],end[k]) for k in mid}
            _,stamp,state = read(root/f"ck/ck_{step:09d}.h5",precise=True)
            if stamp!=clock or state["x_chem_2"][0]!=float(info["final_x"]):
                raise ValueError("Inconsistent endpoint for LW normalization")
            peaks = peak_lw(dt,lw1,lw2,state["x_chem_2"])
            # Normalize the signed chemical sources to the final mass.
            # Transport and advective dilution are separate ledger entries.
            yield dict(step=step,time_s=clock[0],time_lo_s=clock[1],dt_s=dt,
                       x_before=float(info["initial_x"]),x_after=float(info["final_x"]),
                       **{k+"_x":v for k,v in terms.items()},
                       closure_x=math.fsum(terms[k] for k in CHANNELS)-terms["net"],
                       worst_shell_gap=max(g1,g2),**peaks,
                       midpoint_g_s=mid["net"],endpoint_g_s=end["net"])
        if next(rows,None) is not None:
            raise ValueError("Extra stage records")


if __name__=="__main__":
    rows = list(contributions(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
