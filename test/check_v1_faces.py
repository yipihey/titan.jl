"""Audit a v1 convection comparison against checkpoints and native force profiles.

python3 -B test/check_v1_faces.py RUN PREFIX_SHA256 FACES_CSV OUTPUT_DIR STEP ...
"""
from itertools import groupby
import math
from pathlib import Path
import struct
import sys

from check_radiation_trace import rows, save
from cloud_prefix import pinned_provenance
from compare_cloud_forces import snapshot


def check_face(snap, field, i):
    state = snap.state
    j = i+1
    if not (field["face"]==j and field["r_cm"]==state["r"][j] and field["speed"]==state["w"][j]
            and field["inner_K"]==state["T"][i] and field["outer_K"]==state["T"][j]
            and field["inner_rho"]==state["rho"][i] and field["outer_rho"]==state["rho"][j]):
        raise ValueError("Wrong shell or checkpoint")
    for key,value in (("mom_gravity",-field["g"]),("mom_pressure",field["pressure_accel"]),
                      ("mom_radiation",field["radiation_accel"]),("parcel_flux",field["flux"])):
        if struct.pack("<f",value)!=struct.pack("<f",snap.frame[key][i]):
            raise ValueError(f"Mismatch with saved {key} at step {field['step']} face {j}")
    if not all(map(math.isfinite,field.values())):
        raise ValueError("Invalid diagnostic")
    if field["mass"]!=(snap.mass[i]+snap.mass[j])/2:
        raise ValueError("Changed dual volume")
    if field["speed"]==0 and any(field[k] for k in ("flux","frequency_flux","geometry_flux","legacy_flux")):
        raise ValueError("Heat at zero speed")


def shell_heat(snap, fields, key):
    powers = [0.,*(4*math.pi*r["r_cm"]**2*r[key] for r in fields),0.]
    # Match -diff(power) including the sign of zero on inactive faces.
    return [-(b-a)/mass for a,b,mass in zip(powers[:-1],powers[1:],snap.mass,strict=True)]


def summary(snap, fields):
    for i,f in enumerate(fields):
        check_face(snap,f,i)
    actual = shell_heat(snap,fields,"flux")
    if any(struct.pack("<f",v)!=struct.pack("<f",stored) for v,stored in
           zip(actual,snap.frame["cv_heat"],strict=True)):
        raise ValueError("Different net convective heating")
    i = max(range(len(actual)),key=lambda j:abs(actual[j]))
    row = dict(step=int(fields[0]["step"]),time_s=snap.time,time_lo_s=snap.time_lo,
               peak_shell=i+1,outer_cm=snap.state["r"][i+1],peak_heat=actual[i],
               inward_faces=sum(r["flux"]<0 for r in fields),
               outward_faces=sum(r["flux"]>0 for r in fields))
    for label in ("frequency","geometry","legacy"):
        key = label+"_flux"
        heat = shell_heat(snap,fields,key)
        row[label+"_at_peak"] = heat[i]
        row[label+"_max_change"] = max(abs(a-b) for a,b in zip(actual,heat,strict=True))
        row[label+"_reversals"] = sum((f[key]<0<f["flux"] or f["flux"]<0<f[key]) for f in fields)
    return row


def compare(run,pin,path,out,steps):
    pinned_provenance(run,pin,sorted({0,*steps}))
    report,peaks = [],[]
    for step,(index,group) in zip(steps,groupby(rows(path),key=lambda s:int(s["step"])),strict=True):
        snap = snapshot(run,step)
        data = [{k:float(v) for k,v in r.items()} for r in group]
        if step!=index or len(data)!=len(snap.mass)-1:
            raise ValueError("Wrong extent or history")
        result = summary(snap,data)
        report.append(result)
        for face in (result["peak_shell"]-1,result["peak_shell"]):
            if 1<=face<=len(data):
                peaks.append(data[face-1])
    out.mkdir()
    save(out/"summary.csv",report)
    save(out/"peaks.csv",peaks)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:5]),list(map(int,sys.argv[5:])))
