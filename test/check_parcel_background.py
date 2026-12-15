"""Check the LTE pressure comparison using the full stored group energies.

Usage: python3 -B test/check_parcel_background.py RUN PREFIX SNAPSHOTS.csv
A face contributes absolute power once. These sums describe exposure of
the convection calculation to an assumption, never a net luminosity.
"""
import csv
from itertools import groupby
import math
from pathlib import Path
import struct
import sys

from check_radiation_trace import rows
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config, read
from force_window import saved_frames

A_RAD = 4*5.670374419e-5/2.99792458e10


def f32(x):
    return struct.unpack("<f",struct.pack("<f",x))[0]


def measure(root,prefix,table):
    profiles = [(k,list(group)) for k,group in groupby(rows(table),lambda r:int(r["step"]))]
    steps = [k for k,_ in profiles]
    assert steps and steps==sorted(set(steps))
    pinned_provenance(root,prefix/"prefix.sha256",steps)
    snapshots = (r for r in saved_frames(root,steps[0],steps[-1],precise=True) if r[0] in steps)
    for (k,profile),(step,t,frame) in zip(profiles,snapshots,strict=True):
        cfg,clock,state = read(root/"ck"/f"ck_{k:09d}.h5",precise=True)
        groups = range(1,checkpoint_config(cfg)["radiation"]["ngroups"]+1)
        assert clock==t and step==k and len(profile)==len(state["T"])>1
        ratios,powers = [],[]
        for i,row in enumerate(profile):
            T,r = state["T"][i],state["r"][i+1]
            assert int(row["zone"])==i+1 and float(row["T_K"])==T and float(row["r_cm"])==r
            ambient,gas,rad,eq = (float(row[key]) for key in ("ambient","gas","rad","equilibrium"))
            assert ambient==gas+rad and gas>0 and rad>=0 and T>0
            # Allow different evaluation order of the fourth power and division by three.
            assert math.isclose(A_RAD*T**4/3,eq,rel_tol=4*sys.float_info.epsilon)
            parts = [frame[f"f_{g}"][i]*state[f"E_{g}"][i] for g in groups]
            # Positive terms. Only the Eddington factors are reduced to Float32.
            assert min(parts)>=0 and math.isclose(math.fsum(parts),rad,rel_tol=2**-23)
            ratios.append(eq/ambient)
            flux = float(row["flux"])
            if i+1<len(profile):
                assert f32(flux)==frame["parcel_flux"][i]
                powers.append(4*math.pi*r*r*flux)
            else:
                assert flux==0
        yield summary(k,state["T"],ratios,powers)


def summary(step,T,ratios,powers):
    assert len(T)==len(ratios)==len(powers)+1
    assert all(math.isfinite(x) for x in T+ratios+powers)
    cold = T.index(min(T))
    peak = max(range(len(powers)),key=lambda i:abs(powers[i]))
    gross = math.fsum(map(abs,powers))
    exposed = math.fsum(abs(x) for i,x in enumerate(powers) if max(ratios[i:i+2])>=1)
    hotter = math.fsum(abs(x) for i,x in enumerate(powers) if x*(T[i+1]-T[i])>0)
    return dict(step=step,shells=len(T),coldest=cold+1,cold_K=T[cold],cold_ratio=ratios[cold],
                incompatible=sum(v>=1 for v in ratios),peak_ratio=max(ratios),
                peak_face=peak+1 if gross else None,peak_power=powers[peak] if gross else None,
                inner_ratio=ratios[peak] if gross else None,outer_ratio=ratios[peak+1] if gross else None,
                gross_erg_s=gross,exposed_fraction=exposed/gross if gross else None,
                hotter_fraction=hotter/gross if gross else None)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = list(measure(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
