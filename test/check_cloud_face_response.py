"""Check a cloud_drivers replay against its native export and parcel_limits trial.

python3 -B test/check_cloud_face_response.py RUN PIN DRIVERS LIMITS FACE OUTPUT
"""
import math
from pathlib import Path
import struct
import sys

from check_radiation_trace import rows, save
from cloud_prefix import pinned_provenance
from cloud_enthalpy import A_RAD, measure
from compare_cloud_forces import snapshot


def check(root, pin, drivers, limits, face, output):
    full = [s for s in rows(drivers/"transfer.csv") if s["mode"]=="full"]
    production = [s for s in full if s["background"]=="evolved"]
    material = [s for s in full if s["background"]=="material"]
    trial = [s for s in rows(limits/"limits.csv")
             if s["radiation"]=="true" and s["frozen"]=="false" and int(s["zone"])==face]
    steps = list(range(int(production[0]["step"]),int(production[-1]["step"])+1))
    pinned_provenance(root,pin,[0,*steps])
    results = []
    i,j = face-1,face
    for step,prod,gas,test in zip(steps,production,material,trial,strict=True):
        assert step==int(prod["step"])==int(gas["step"])==int(test["step"])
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
            assert float(prod[key])==float(gas[key])==(float(test[key])+float(test["outer_"+key]))/2
        # Invert A = Δlnρ − ΔlnP / Γ₁ for the two pressure choices.
        # Radiation temperature uses all the evolved groups in this shell.
        drho = math.log(state["rho"][j]/state["rho"][i])
        def pressure_jump(row):
            return (drho-float(row["A"]))*float(row["gamma"])
        def temperature(k):
            ng = snap.config["radiation"]["ngroups"]
            return (math.fsum(state[f"E_{g}"][k] for g in range(1,ng+1))/A_RAD)**0.25
        records = dict(step=step,time_lo_s=snap.time_lo,**h,
                       inner_K=state["T"][i],outer_K=state["T"][j],
                       inner_rad_K=temperature(i),outer_rad_K=temperature(j),
                       dlnrho=drho,dlnp_evolved=pressure_jump(prod),dlnp_material=pressure_jump(gas),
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
