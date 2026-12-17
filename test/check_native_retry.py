"""Check the recorded post-Newton IR failures and work against the archived run."""
import csv
import math
import subprocess
from pathlib import Path
import sys

from check_weak_cloud_step import same_state, require, read
from cloud_ir_chords import stages
from cloud_ir_link import check_stage
from compare_cloud_states import shell_volume


def check(control,trial,faces):
    cost, = read(trial/"solver.csv")
    step = int(cost["step"])
    for n in (step-1,step):
        same_state(control,trial,n)
    original, = [r for r in read(control/"solver.csv") if int(r["step"])==step]
    subprocess.run(["h5diff","-q",control/f"ck/ck_{step:09d}.h5",faces/"bins-1.h5"],check=True)
    require(all(r==original[k] for k,r in cost.items() if k!="wall_s"),"Solver decisions differ")
    solves = read(trial/"returns.csv")
    rays = read(trial/"rays.csv")
    require(len(solves)==int(rays[-1]["call"]) and int(cost["gmres"])==int(solves[-1]["gmres"]),
            "Incomplete solves")
    for i,s in enumerate(solves,1):
        require(int(s["call"])==i and s["converged"]=="true","Expected converged Newton solves")
    prev = 0
    for row,(idx,data,old) in zip(rays,stages(faces),strict=True):
        # A separate replay writes full radial coefficients and angular
        # histories. Reintegrate in total intensities using Python.
        audit = check_stage(data,old,None)
        num = int(row["call"])
        dt,theta = float(row["dt"]),float(row["theta"])
        require(num>prev and all(s["dt"]==row["dt"] and s["theta"]==row["theta"]
                for s in solves[prev:num]),"Stage timing mismatch")
        p = {k[6:]:float(v) for k,v in row.items() if k.startswith("probe_")}
        h = 2.99792458e10*theta*dt
        require(h==p["h"] and math.isclose(p["volume"],shell_volume(p["inner"],p["outer"]),
                                          rel_tol=16*math.ulp(1.)),"Geometry mismatch")
        # Reorder the two divergence differences. Allow roundoff on the
        # scale of the formal and target powers, including cancellation.
        volume_rate = p["volume"]*(p["chi"]+1/h)
        mismatch = math.fsum((p["raw"],-p["target"],-p["shift"]*volume_rate))
        scale = max(abs(p["raw"]),abs(p["target"]),abs(p["shift"]*volume_rate))
        require(abs(mismatch)<=16*math.ulp(scale),"Streaming power mismatch")
        require(p["mean"]+p["shift"]==p["corrected"] and p["mean"]>0,"Bad angular update")
        passed = p["corrected"]>0
        probe = data[int(row["probe"])-1]
        require(audit["step"]==step and audit["dt"]==dt and audit["theta"]==theta and
                audit["ok"]==passed and probe["J"]==p["mean"] and probe["shift"]==p["shift"],
                "Independent replay disagrees")
        require(row["ok"]==row["split"]==str(passed).lower(),"Unexpected rejection")
        require(float(row["minimum"])>=0,"Negative directional intensity")
        yield dict(step=step,stage=idx,last_call=num,stage_dt_s=dt,theta=theta,converged_solves=num-prev,
                   gmres=int(solves[num-1]["gmres"])-(int(solves[prev-1]["gmres"]) if prev else 0),
                   positivity_passed=int(passed),min_zone=int(row["probe"]),
                   formal_erg_cm3=p["mean"],shift_erg_cm3=p["shift"],corrected_erg_cm3=p["corrected"],
                   moment_erg_cm3=p["energy"],chi_dr=p["chi"]*(p["outer"]-p["inner"]),
                   power_zone=audit["zone"],annulus_ratio=audit["native"],
                   continuous_ratio=audit["continuous"],power_violations=audit["violations"],
                   ray_error=audit["ray_error"])
        prev=num


if __name__=="__main__":
    rows = list(check(*map(Path,sys.argv[1:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
