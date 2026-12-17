"""Bound H₂ channel export errors and compare endpoint sources to accepted changes.

python3 -B scripts/cloud_rate_precision.py CLOUD_SLICE > centre.csv
Only use fixed regular primordial spheres with saved profiles and checkpoint
states at every step. The enclosure covers Float32 storage alone.
"""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys
import tomllib

from cloud_central_h2 import profile_terms
from cloud_chemistry import CHANNELS, measure, rate
from cloud_prefix import history, pinned_provenance, recorded_span, valid_advance
from compare_cloud_states import checkpoint_config, read
from force_window import saved_frames


def bounds(value, exponent):
    """Closed rounding interval of a frexp fraction stored in Float32."""
    if not value:
        return Fraction(0),Fraction(0)
    # Each nonzero magnitude lies in [1/2,1) before rounding. Within
    # that bin the spacing is 2^-24. At either edge intersect with
    # the bin, treating ties conservatively. Keep the recorded exponent.
    unit=Fraction(2)**int(exponent)
    half=unit/(1<<25)
    x=Fraction(abs(value))
    lo,hi=max(unit/2,x-half),min(unit,x+half)
    if not lo<=x<=hi:
        raise ValueError("Invalid binary fraction")
    return (lo,hi) if value>0 else (-hi,-lo)


def cancellation(f,k):
    total=lo=hi=0
    for key in CHANNELS:
        value=rate(f,key,k)
        total+=Fraction(value)
        left,right=bounds(value,f["exp2_h2_rate_"+key][k])
        lo+=left
        hi+=right
    net=rate(f,"net",k)
    a,b=bounds(net,f["exp2_h2_rate_net"][k])
    return dict(channel_sum=float(total),lower=float(lo),upper=float(hi),
                sign_uncertain=lo<=0<=hi and lo<hi,opposite=total*Fraction(net)<0,
                intersects_net=max(lo,a)<=min(hi,b),
                ratio=float(total/Fraction(net)) if net else None)


def report(root):
    pin=root/"pin"
    start,stop=recorded_span(pin,1)
    pinned_provenance(root,pin/"prefix.sha256",range(start,stop+1))
    cfg=tomllib.loads((root/"config.toml").read_text())
    mesh=cfg["mesh"]
    if (mesh["mode"]!="eulerian" or mesh["geometry"]!="spherical" or
        not mesh["regular_centre"] or not cfg["convection"]["enabled"]):
        raise ValueError("Expected a regular fixed sphere with convection")
    costs=history(pin/"solver.csv",((n,None) for n in range(start+1,stop+1)))[1]
    for n,stamp,f in saved_frames(root,start,stop,precise=True):
        raw,time,x=read(root/f"ck/ck_{n:09d}.h5",precise=True)
        if time!=stamp or checkpoint_config(raw)!=cfg:
            raise ValueError("Inconsistent frame and checkpoint")
        if n==start:
            grid=x["r"]
        else:
            cost=costs[n-start-1]
            dt=float(cost["dt_s"])
            if (x["r"]!=grid or not valid_advance(old,time,dt) or
                    time!=(float(cost["time_s"]),float(cost["time_lo_s"]))):
                raise ValueError("Grid or elapsed time changed")
            row=measure(f,dict(step=n,t_s=time[0],dt_s=dt),x,0)
            src=profile_terms(x,f["cv_Dmix"][0],row["net"],row["nH_tot"])
            errors=[cancellation(f,k) for k in range(len(x["rho"]))]
            counts={"shells_"+name:sum(r[name] for r in errors)
                    for name in ("sign_uncertain","opposite","intersects_net")}
            yield dict(step=n,dt_s=dt,T_K=row["T_K"],xH2=row["xH2"],dx=row["xH2"]-prior,
                       frozen_chem_dx=dt*src["chemistry_s"],frozen_adv_dx=dt*src["advection_s"],
                       frozen_mix_dx=dt*src["mixing_s"],frozen_total_dx=dt*src["total_s"],
                       **{k:row[k] for k in (*CHANNELS,"net")},**errors[0],**counts)
        prior=x["x_chem_2"][0]
        old=time


if __name__=="__main__":
    data=list(report(Path(sys.argv[1])))
    out=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
