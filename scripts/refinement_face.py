"""Signed TR-BDF2 energy across one interior face, positive outward.

python3 -B scripts/refinement_face.py RUN REFINEMENT_DIR FACE > stages.csv
Requires shells=true and save_substeps=true. Use only for a free step on
a fixed spherical grid. Intermediate stages are never restart states.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_enthalpy import K_BOLTZ, M_H
from compare_cloud_states import read
from refinement_cost import stamp
from refinement_heat import audit


def stages(root, out, face, *, initial_root=None):
    # Reuse the whole-grid checks for matching powers on both sides,
    # continuity between steps, quadrature, and the archived control.
    verified = list(audit(root,out,initial_root=initial_root))
    step = verified[0]["step"]
    yield from checked_stages(root,out,face,step)


def checked_stages(root,out,face,step):
    """Read stage temperatures and velocities after the caller audits all shared faces."""
    cfg,start,initial = read(root/"ck"/f"ck_{step-1:09d}.h5",precise=True)
    if not 1 <= face < len(initial["T"]):
        raise ValueError("Expected an interior face")
    area = 4*math.pi*initial["r"][face]**2
    i,j = face-1,face
    last = None
    with (out/"substeps.csv").open() as stream, (out/"shells.csv").open() as data:
        faces = (s for s in csv.DictReader(data) if int(s["shell"])==face)
        for sub,row in zip(csv.DictReader(stream),faces,strict=True):
            n = int(sub["bins"])
            if n != last:
                before,t,seq,last = initial,start,0,n
            if stamp(sub,"from")!=t or sub["mode"]!="trbdf2":
                raise ValueError("Unexpected starting clock or method")
            seq += 1
            stem = f"bins-{n}-step-{seq}"
            # A single-step replay can store just the TR state and
            # the checked reference endpoint, without substep copies.
            if n==1 and seq==1 and (out/"tr-stage-only.h5").is_file():
                midpoint,endpoint = "tr-stage-only.h5","bins-1.h5"
            else:
                midpoint,endpoint = stem+"-tr-only.h5",stem+"-end.h5"
            model,_,tr = read(out/midpoint,precise=True)
            config,t,end = read(out/endpoint,precise=True)
            if not (model==cfg==config and tr["r"]==end["r"]==initial["r"] and
                    t==stamp(sub,"time") and end["T"][i]==float(row["final_T"]) and
                    end["rho"][i]==float(row["final_rho"])):
                raise ValueError("Stage or endpoint mismatch")
            w = 1/math.sqrt(2)
            for stage,weight in (("tr",w),("end",1-w)):
                def value(field,k):
                    if stage=="tr":
                        return (before[field][k]+tr[field][k])/2
                    return end[field][k]
                speed = value("w",face)
                a,b = value("T",i),value("T",j)
                scale = K_BOLTZ/M_H*(a*value("rho",i)+b*value("rho",j))/2
                power = float(row[stage+"_outer_erg_s"])
                if not (math.isfinite(speed) and 0<scale<math.inf):
                    raise ValueError("Invalid gas state")
                yield dict(step=step,bins=n,seq=seq,stage=stage,face=face,inner_K=a,outer_K=b,
                           speed_cm_s=speed,power_erg_s=power,
                           transferred_erg=weight*float(sub["dt_used"])*power,
                           over_thermal=power/area/speed/scale if speed>0 else None)
            before = end


if __name__=="__main__":
    records = list(stages(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
