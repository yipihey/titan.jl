"""Find the first infrared power violation in a contiguous native replay."""
import csv
from pathlib import Path
import subprocess
import sys

from check_weak_cloud_step import read, require
from cloud_ir_chords import stages
from cloud_ir_link import check_stage
from cloud_ray_balance import history
from cloud_retry_cost import GAMMA, C2


def audit(root, trial):
    seq = read(trial/"sequence.csv")
    solves = {int(r["step"]):r for r in read(root/"solver.csv")}
    first = int(seq[0]["step"])
    records = iter(stages(trial))
    count = 0
    for i,(step,end) in enumerate(zip(seq,read(trial/"ends.csv"),strict=True),first):
        original = solves[i]
        require(i==int(step["step"])==int(end["step"]) and original["mode"]==step["mode"]=="trbdf2",
                "Missing or non-TR-BDF2 step")
        for key in ("time_s","time_lo_s","dt_s","rejected_newton","rejected_error","gmres"):
            require(original[key]==step[key],"Changed solver history "+key)
        ck = root/f"ck/ck_{i:09d}.h5"
        subprocess.run(["h5diff","-q",ck,trial/f"trial-{i}.h5"],check=True)
        last = int(end["last"])
        require(last>=count+2,"Missing accepted stages")
        for j in range(count+1,last+1):
            idx,data,old = next(records)
            require(idx==j and int(data[0]["step"])==i,"Wrong stage")
            rec = check_stage(data,old,None,expected=history(ck,len(data)) if j==last else None)
            if j>=last-1:
                theta,factor = (1.,C2) if j==last else (.5,GAMMA)
                require(rec["ok"] and rec["theta"]==theta and rec["dt"]==factor*float(step["dt_s"]),
                        "Accepted stage mismatch")
            if j==last:
                require(rec["history_error"]<1e-12,"Unresolved angular history discrepancy")
            yield dict(accepted=int(j>=last-1),first_face_weight=data[0]["wt"],
                       first_face_tau=data[0]["tau"],**rec)
        count = last
    require(next(records,None) is None,"Extra stages")


if __name__=="__main__":
    rows = list(audit(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
