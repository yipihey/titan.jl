"""Check a cloud_drivers replay against its native export and parcel_limits trial.

python3 -B test/check_cloud_face_response.py RUN PIN DRIVERS LIMITS FACE OUTPUT
"""
import math
from pathlib import Path
import struct
import sys

from check_radiation_trace import rows, save
from cloud_prefix import pinned_provenance
from cloud_enthalpy import measure
from compare_cloud_forces import snapshot


def check(root, pin, drivers, limits, face, output):
    production = [s for s in rows(drivers/"transfer.csv") if s["mode"]=="full" and s["background"]=="evolved"]
    trial = [s for s in rows(limits/"limits.csv")
             if s["radiation"]=="true" and s["frozen"]=="false" and int(s["zone"])==face]
    steps = list(range(int(production[0]["step"]),int(production[-1]["step"])+1))
    pinned_provenance(root,pin,[0,*steps])
    results = []
    i,j = face-1,face
    for step,prod,test in zip(steps,production,trial,strict=True):
        assert step==int(prod["step"])==int(test["step"])
        snap = snapshot(root,step)
        h = measure(snap,face)
        state,f = snap.state,snap.frame
        flux = float(prod["flux"])
        for key,value in (("parcel_flux",flux),("parcel_speed",h["speed_cm_s"])):
            assert struct.pack("<f",f[key][i])==struct.pack("<f",value)
        power = flux*4*math.pi*h["radius_cm"]**2
        assert abs(power-h["power_erg_s"])<=h["error_erg_s"]
        assert h["radius_cm"]==float(test["r_cm"])
        for key in ("gamma","delta","cp"):
            assert float(prod[key])==(float(test[key])+float(test["outer_"+key]))/2
        records = dict(step=step,time_lo_s=snap.time_lo,**h,
                       inner_K=state["T"][i],outer_K=state["T"][j],
                       inner_cv=f["cv_heat"][i],outer_cv=f["cv_heat"][j],
                       inner_line_loss=f["h2_line_net"][i]/state["rho"][i],
                       outer_line_loss=f["h2_line_net"][j]/state["rho"][j],
                       inner_gamma=float(test["gamma"]),outer_gamma=float(test["outer_gamma"]),
                       original_drive=float(test["sup"]),modified_drive=float(test["trial_sup"]))
        assert all(v is None or math.isfinite(v) for v in records.values())
        results.append(records)
    save(output,results)


if __name__=="__main__":
    check(*map(Path,sys.argv[1:5]),int(sys.argv[5]),Path(sys.argv[6]))
