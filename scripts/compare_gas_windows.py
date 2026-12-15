"""Compare two audited projection replays at every prescribed observation time.

Run compare_projection_window.py first on each replay. Intermediate accepted
steps need not coincide. Each trajectory must start with the same warmup.
"""
from itertools import groupby
from pathlib import Path
import subprocess
import sys

from compare_projection_window import compare,records,save
from lw_budget import paired_peaks


def landings(path):
    for n,(goal,group) in enumerate(groupby(records(path/"sequence.csv"),
                                            lambda r:int(r["goal"])),1):
        if n!=goal:
            raise ValueError("Unexpected observation order")
        row=list(group)[-1]
        yield (int(row["step"]),float(row["time_s"]),float(row["time_lo_s"]))


def contrast(a,b,out):
    profiles=[]
    peaks=[]
    for goal,(left,right) in enumerate(zip(landings(a),landings(b),strict=True),1):
        x,y=a/f"trial-{left[0]}.h5",b/f"trial-{right[0]}.h5"
        if left[1:]!=right[1:]:
            raise ValueError("Different observation times")
        if goal==1:
            subprocess.run(["h5diff","-q",x,y],check=True)
            continue
        keys=dict(goal=goal,reference_step=left[0],trial_step=right[0])
        lw=paired_peaks(x,y)
        if (lw["time_s"],lw["time_lo_s"])!=left[1:]:
            raise ValueError("Wrong checkpoint clock")
        peaks.append(dict(**keys,**lw))
        rows=list(compare(x,y))
        band=[r["max_abs"] for r in rows if r["field"]==f'E_{lw["group"]}']
        if band!=[lw["max_abs"]]:
            raise ValueError("Missing or inconsistent band difference")
        profiles.extend(dict(**keys,time_lo_s=left[2],**row) for row in rows)
    if not peaks:
        raise ValueError("Missing comparison")
    out.mkdir()
    save(out/"profiles.csv",profiles)
    save(out/"lw.csv",peaks)


if __name__=="__main__":
    if len(sys.argv)!=4:
        raise SystemExit("Expected REFERENCE TRIAL OUTPUT")
    contrast(*map(Path,sys.argv[1:]))
