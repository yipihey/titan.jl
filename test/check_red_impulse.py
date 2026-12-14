"""Check one fixed face throughout a sequence of exact single-step replays.

python3 -B test/check_red_impulse.py PARENT CHILD CHILD_PIN STAGES NEW_OUT FIRST LAST
"""
from pathlib import Path
import sys

from check_cloud_momentum import check, interval_balance
from check_radiation_trace import rows, save
from cloud_enthalpy import K_BOLTZ, M_H
from cloud_prefix import continuation_step, pinned_provenance
from compare_cloud_states import shell_volume
from refinement_face import stages
from refinement_cost import stamp


def audit(parent, child, pin, folder, out, first, last):
    if not continuation_step(parent,child) < first <= last:
        raise ValueError("Expected a continuous window after the branch")
    pinned_provenance(child,pin,range(first-1,last+1))
    history, heat, budgets, shells = [], [], [], []
    for step in range(first,last+1):
        directory = folder/str(step)
        row, = check(child,directory,states=True,initial_root=parent)
        face = row.get("face",1)
        if int(row["step"])!=step or int(row["bins"])!=1:
            raise ValueError("Different replay interval")
        if history:
            prev = history[-1]
            if (prev.get("face",1)!=face or stamp(prev,"time")!=stamp(row,"from") or
                    (prev["new_g"],prev["new_u"])!=(row["old_g"],row["old_u"])):
                raise ValueError("Discontinuous momentum history")
        history.append(row)
        heat.extend(stages(child,directory,face,initial_root=parent))
        # stages() has already checked every initial state and both
        # bounding face powers. Compare net heat to a material scale.
        profile = rows(directory/"shells.csv")
        for i in (face-1,face):
            r = profile[i]
            inner = float(profile[i-1]["outer_cm"]) if i else 0.
            mass = float(r["initial_rho"])*shell_volume(inner,float(r["outer_cm"]))
            T = float(r["initial_T"])
            scale = mass*K_BOLTZ*T/M_H
            q = float(r["heat_erg"])
            shells.append(dict(step=step,shell=i+1,initial_K=T,final_K=float(r["final_T"]),
                               heat_erg=q,thermal_scale_erg=scale,relative=q/scale))
        budgets.append(dict(first=step,last=step,face=face,**interval_balance([row])))
    if first!=last:
        budgets.append(dict(first=first,last=last,face=face,**interval_balance(history)))
    out.mkdir()
    save(out/"impulse.csv",budgets)
    save(out/"heat.csv",heat)
    save(out/"shells.csv",shells)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:6]),*map(int,sys.argv[6:]))
