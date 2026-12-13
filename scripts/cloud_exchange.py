"""Join a pinned cloud ledger to an offline face replay. No evolution.

python3 -B scripts/cloud_exchange.py RUN REFERENCE CONTRAST_CSV > monitor.csv
"""
import csv
import math
from pathlib import Path
import sys

from cloud_parcel_pressure import pressure_share
from force_window import saved_frames


def rows(file):
    with file.open() as stream:
        yield from csv.DictReader(stream)


def stage_energy(dt, mid, end):
    # The two TR-BDF2 weights simplify to 1/√2 and its complement.
    w = 1 / math.sqrt(2)
    return dt * (w * mid + (1-w) * end)


def energy_history(ref):
    solver = rows(ref / "solver.csv")
    stages = rows(ref / "h2_stages.csv")
    ledger = rows(ref / "conservation.csv")
    for step,(advance,budget) in enumerate(zip(solver,ledger,strict=True),1):
        mid, end = next(stages,None), next(stages,None)
        if mid is None or end is None:
            raise ValueError(f"Missing H₂ stage at step {step}")
        if (advance["mode"], mid["stage"], end["stage"]) != ("trbdf2", "midpoint", "endpoint"):
            raise ValueError("Expected two ordered TR-BDF2 stages")
        if any(int(r["step"]) != step for r in (advance, budget, mid, end)):
            raise ValueError("Inconsistent step or time")
        dt = float(advance["dt_s"])
        energy = {}
        for key in ("held", "escaped"):
            a, b = (float(stage[key+"_erg_s"]) for stage in (mid, end))
            recorded = float(budget["h2_"+key+"_erg"])
            # As in refinement_heat.py, allow rounding in both weights,
            # products and sums. Use gross contributions if signs differ.
            if not all(map(math.isfinite,(dt,a,b,recorded))) or dt<=0:
                raise ValueError(f"Invalid stage data at {step}")
            if abs(recorded-stage_energy(dt,a,b)) > 8*math.ulp(stage_energy(dt,abs(a),abs(b))):
                raise ValueError(f"Stage energy mismatch at {step}")
            energy[key+"_erg"] = recorded

        yield step,float(advance["time_s"]),energy
    if next(stages,None) is not None:
        raise ValueError("Extra stages")


def monitor(run, ref, contrast):
    history = list(energy_history(ref))
    faces = rows(contrast)
    for (step,t,f),(i,time,energy) in zip(saved_frames(run,1,len(history)),history,strict=True):
        if (step,t)!=(i,time):
            raise ValueError("Inconsistent step or time")
        active = 0
        negative = 0
        min_w = negative_power = 0.
        speed = deficit = q = power = 0.
        peak = 0
        for zone in range(1, len(f["cv_w"])):
            face = {k:float(v) for k,v in next(faces).items()}
            if (face["step"], face["time_s"], face["zone"]) != (step,t,zone):
                raise ValueError("Inconsistent face")
            if not all(map(math.isfinite,face.values())):
                raise ValueError("Invalid face state")
            luminosity = 4*math.pi*face["r_cm"]**2*abs(face["flux"])
            power = max(power, luminosity)
            if face["speed"] < 0:
                # Keep violations of the speed constraint visible and
                # include their measured flux in the global maximum.
                negative += 1
                min_w = min(min_w,face["speed"])
                negative_power += luminosity
                continue
            if face["speed"] == 0:
                if face["flux"] != 0:
                    raise ValueError("Stationary parcel carries heat")
                continue
            active += 1
            speed = max(speed,face["speed"])
            if abs(face["deficit"]) > abs(deficit):
                deficit, peak = face["deficit"], zone
            change = face["theta"]*face["T"]
            if change > 0:
                for side in ("inner", "outer"):
                    q = max(q, pressure_share(face["eq_"+side], face["gas_"+side], face["T_"+side], change))
        values = dict(step=step,time_s=t,**energy,active_faces=active,max_w_cm_s=speed,
                      peak_face=peak,peak_signed_deficit=deficit,max_warm_pressure_share=q,
                      max_abs_conv_erg_s=power,max_pturb_over_gas=max(f["cv_PtP"]),
                      sum_abs_turb_erg_s=math.fsum(map(abs,f["cv_Q"])),
                      centre_heat_erg_g_s=f["cv_heat"][0],negative_faces=negative,
                      most_negative_cm_s=min_w,negative_abs_power_erg_s=negative_power)
        if not all(map(math.isfinite,values.values())):
            raise ValueError("Nonfinite diagnostic")
        yield values
    if next(faces,None) is not None:
        raise ValueError("Extra faces")


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    for row in monitor(*map(Path,sys.argv[1:])):
        if row["step"] == 1:
            writer.writerow(row.keys())
        writer.writerow(row.values())
