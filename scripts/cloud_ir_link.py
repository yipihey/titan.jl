"""Check recorded matched IR stages against independent chord integrals.

python3 -B scripts/cloud_ir_link.py FOLDER > coupling.csv
The stage identity is sequential within one fresh trial, including
failed tests, repeated endpoints and rejected step attempts.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_ir_profile import sources
from cloud_ir_chords import chords, integrate, power_limits, stages


def directional(data,old,gains,*,expected=None,exit_face=None,profile=None):
    """Reintegrate every prescribed ray and locate the worst total
    intensity at the stage endpoint. The BDF input can be fictitious."""
    n = len(data)
    r = [0.]+[s["r"] for s in data]
    bath = data[0]["bath"]
    theta = data[0]["theta"]
    invh = 1/data[0]["h"]
    half = len(old)//2
    minimum = None
    negative = 0
    raw_min = math.inf
    worst = 0.
    for j in range(n):
        (_,lengths), = chords(r,j,0)
        first = j*n-j*(j-1)//2
        I = bath
        for direction,shells in ((0,range(n-1,j-1,-1)), (half,range(j,n))):
            for i in shells:
                if direction and i>j:
                    I *= gains.get(i+1,1.)
                x = data[i]
                old_excess = old[first+i-j+direction]
                a = x["chi"]+invh
                depth = a*lengths[i-j]
                weight = -math.expm1(-depth)
                if profile is None:
                    S = bath+(x["emit"]+old_excess*invh)/a
                    angle = S+(I-S)*(weight/depth)
                    exit_source = S*weight
                else:
                    src = profile[first+i-j+direction]
                    angle = I*(weight/depth)+src.mean
                    exit_source = src.exit
                I = I*math.exp(-depth)+exit_source
                if direction and exit_face is not None and i+1==exit_face[0]:
                    exit_face[1].append(I)
                raw_min = min(raw_min,angle)
                if x["bad"]:
                    continue
                corrected = angle*(1+x["shift"]/x["J"])
                previous = bath+old_excess
                new = (corrected-(1-theta)*previous)/theta
                if not math.isfinite(new):
                    raise ValueError("Nonfinite ray")
                negative += new<0
                if expected is not None:
                    column = 1 if direction else 0
                    idx = first+i-j
                    saved = math.fsum([bath,float(expected[column][idx]),float(expected[column+2][idx])])
                    worst = max(worst,abs(new-saved)/max(abs(saved),bath))
                if minimum is None or new<minimum["min_I"]:
                    minimum = dict(min_I=new,at_shell=i+1,annulus=j+1,
                                   direction="out" if direction else "in",
                                   previous=previous,angle=angle,corrected=corrected)
    if bool(data[0]["ok"]) != (minimum is not None and negative==0):
        raise ValueError("Independent positivity test differs from solver")
    if minimum is None:
        minimum = dict(min_I=None,at_shell=None,annulus=None,direction=None,
                       previous=None,angle=None,corrected=None)
    return dict(raw_min=raw_min,negative=negative,**minimum,
                history_error=worst if expected is not None else None)


def check_stage(data, old, link, *, expected=None, kind="constant"):
    profile = None if kind=="constant" else sources(data,old,chords,kind)
    # A control can begin before any face is moment-only. In that
    # case probe the first interior face. Still test power in all shells.
    if link is None and not all(0<=x["wt"]<=1 for x in data[:-1]):
        raise ValueError("Invalid flux weight")
    k = (int(link["j"])-1 if link is not None else
         max((i+1 for i,x in enumerate(data[:-1]) if x["wt"]==0),default=1))
    if not 1<=k<len(data):
        raise ValueError("Need an interior transition")
    left,right = data[k-1:k+1]
    if not ((left["wt"]==0 or link is None and k==1) and all(r["wt"]>0 for r in data[k:-1])):
        raise ValueError("Expected the outermost moment-only face")
    gain,gap,gains = 1.,None,{}
    if link is not None:
        if any(float(link[key])!=right[key] for key in ("id","step","theta","dt")):
            raise ValueError("Unmatched link record")
        gain = float(link["gain"])
        if not gain>=0 or not float(link["minimum"])>=0:
            raise ValueError("Negative boundary intensity")
        gains[k+1] = gain
        gap = abs(float(link["gap"]))/(4*math.pi*left["r"]**2*left["J"])
    elif "gain" in right:
        raise ValueError("Cannot treat a distributed experiment as a control")
    if "gain" in right:
        for j in range(1,len(data)):
            a,b = data[j-1:j+1]
            if not b["gain"]>=0 or not b["minimum"]>=0:
                raise ValueError(f"Negative outgoing value at {link['id']}, face {j}")
            gains[j+1] = b["gain"]
            target = (1-a["wt"])*(a["lab_c"]-a["ray_c"])
            scale = 4*math.pi*a["r"]**2*a["J"]
            gap = max(gap,abs(target-b["increment"])/scale)
    # Impose the recorded illumination directly, independent of the
    # incremental sweep used in Julia. Check J, the pressure integral,
    # both face powers and incorporation of the link only on the right.
    peak = 0.
    for zone in range(k,min(len(data),k+2)+1):
        # There is no net ray or lab power through the zero-area origin.
        x = data[zone-2] if zone>1 else dict(ray_c=0.,lab_c=0.)
        y = data[zone-1]
        press = []
        pin,pout,mean,_ = integrate(data,old,zone,0,boundary=gains,pressure=press,profile=profile)
        inc = y.get("increment",float(link["increment"]) if link is not None and zone==k+1 else 0.)
        # In an isotropic bath the net face flux can vanish. Compare
        # against the sum of hemisphere scales, including background.
        face = 4*math.pi*y["r"]**2*mean
        shift = (pout-y["lab_c"]-pin+x["lab_c"])/y["V"]/(y["chi"]+1/y["h"])
        delta = [(pin-x["ray_c"]-inc)/face,(pout-y["ray_c"])/face,
                 (y["J"]-mean)/mean,math.fsum(press)/mean-y["f"],(shift-y["shift"])/mean]
        if not all(map(math.isfinite,delta)):
            raise ValueError("Nonfinite angular comparison")
        peak = max(peak,*map(abs,delta))
    # These are diagnostic roundoff checks on the near-transition
    # integrals. They do not participate in timestep or solver decisions.
    if peak>1e-12:
        raise ValueError(f"Inconsistent angular record {right['id']}, gap {peak}")
    if gap is not None and not gap<1e-12:
        raise ValueError(f"Unresolved pressure work at {link['id']}")
    limits = [power_limits(data,old,z+1,outer_area=True,profile=profile) for z in range(len(data))]
    def ratio(which):
        name = which+"_limit_c"
        if not all(b[name]>0 for b in limits):
            raise ValueError("Nonpositive upper limit")
        return [x["lab_c"]/b[name] for b,x in zip(limits,data,strict=True)]
    native = ratio("native")
    continuous = ratio("continuous")
    ratios = list(map(max,native,continuous))
    if not all(map(math.isfinite,ratios)):
        raise ValueError("Nonfinite power ratio")
    limits_used={}
    if profile is not None:
        limits_used=dict(incident_limited=sum(x.binding=="incident" for x in profile),
                         exit_limited=sum(x.binding=="exit" for x in profile),
                         min_history=min(old)+right["bath"])
    return dict(id=int(right["id"]),step=int(right["step"]),dt=right["dt"],theta=right["theta"],
                ok=right["ok"],bad=right["bad"],zone=k+1,gain=gain,
                incident_c=left["lab_c"],unadjusted_c=left["ray_c"],
                ray_out_c=right["ray_c"],lab_out_c=right["lab_c"],
                mean=right["J"],shift=right["shift"],energy=right["E"],end_E=right["end_E"],
                f=right["f"],lab_gap=gap,ray_error=peak,
                native=native[k],continuous=continuous[k],
                peak_zone=ratios.index(max(ratios))+1,peak_ratio=max(ratios),
                violations=sum(q>1 for q in ratios),**limits_used,
                **directional(data,old,gains,expected=expected,profile=profile))


def check(folder):
    with (folder/"link.csv").open() as stream:
        for (i,data,old),link in zip(stages(folder),csv.DictReader(stream),strict=True):
            if i!=int(link["id"]):
                raise ValueError("Stage index mismatch")
            yield check_stage(data,old,link)


if __name__=="__main__":
    writer = None
    for rec in check(Path(sys.argv[1])):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=rec,lineterminator="\n")
            writer.writeheader()
        writer.writerow(rec)
    if writer is None:
        raise ValueError("No stage records")
