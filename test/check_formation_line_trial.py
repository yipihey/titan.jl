"""Paired full solves on the same fixed grid, with the original control retained."""
from math import fsum
from pathlib import Path
import sys

from check_formation_controller import BINS, START, main as audit
from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_cloud_states import compare
from compare_projection_window import records, save


def paired(control,trial,n):
    # compare() checks configuration, both clock words, faces, dimensions,
    # density and energy remainders and the H2 populations for both stages.
    steps = []
    peak = {}
    base,case = (folder/f"n{n}" for folder in (control,trial))
    for i,a,b in zip(range(1,n+1),records(base/"sequence.csv"),
                     records(case/"sequence.csv"),strict=True):
        step = START+i
        check(int(a["step"])==step and all(a[key]==b[key] for key in
              ("step","goal","time_s","time_lo_s","dt_s")), "Changed time grid")
        check(0<=int(b["thermal_accepted"])<=int(b["thermal_trials"]), "Invalid trial count")
        for stage in ("tr","trial"):
            path = f"{stage}-{step}.h5"
            for d in compare(base/path,case/path):
                key = d["field"]
                if key not in peak or d["max_abs"]>peak[key]["max_abs"]:
                    peak[key] = dict(n=n,i=i,stage=stage,**d)
        steps.append((a,b))
    return steps,peak.values()


def totals(folder,n,name,steps):
    data = folder/f"n{n}"
    costs = list(rows(data/"cost.csv"))
    rad = list(rows(data/"radiation.csv"))
    for step,s,c,b in zip(range(START+1,START+n+1),steps,costs,rad,strict=True):
        check(int(s["step"])==c["step"]==b["step"]==step, "Unmatched step")
        check(int(s["rejected_error"])==int(s["rejected_newton"])==0, "Unexpected retry")
    counts = ("accepted_newton","gmres","transfers","reuses")
    options = ("thermal_trials","thermal_accepted")
    return dict(n=n,case=name,**{key:sum(int(s[key]) for s in steps) for key in counts},
                **{key:sum(int(s[key]) for s in steps) if name=="trial" else None for key in options},
                gross_erg=fsum(r["absolute_erg"] for r in rad),
                peak_relative=max(r["relative"] for r in rad),
                absolute_imbalance=fsum(abs(float(s["imbalance"])) for s in steps),
                escaped_erg=fsum(float(s["escaped_erg"]) for s in steps),
                held_erg=fsum(float(s["held_erg"]) for s in steps),
                wall_s=fsum(c["wall_s"] for c in costs),
                compile_s=fsum(c["compile_s"] for c in costs),
                allocated_bytes=sum(int(c["bytes"]) for c in costs),
                peak_rss_bytes=max(int(c["peak_rss_bytes"]) for c in costs))


def analyze(root,control,trial,probe,out):
    changes,results = [],[]
    for n in BINS:
        steps,delta = paired(control,trial,n)
        changes.extend(delta)
        for label,folder,seq in zip(("control","trial"),(control,trial),zip(*steps),strict=True):
            results.append(totals(folder,n,label,seq))
        check((probe/f"radiation{n}.csv").read_bytes()==(trial/f"n{n}/radiation.csv").read_bytes(),
              "Reassembled radiation budget differs")
    audit(root,trial,probe,out,control=control)
    save(out/"changes.csv",changes)
    save(out/"totals.csv",results)


if __name__=="__main__":
    analyze(*map(Path,sys.argv[1:]))
