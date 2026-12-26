"""Attach measured solver and energy data to graded_branch_history.jl output."""
import csv
from io import StringIO
from math import fsum, isfinite, sqrt, ulp
from pathlib import Path
import sys

from allocation_windows import summarize
from cloud_prefix import file_digest
from compare_line_profiles import write_table
from graded_timestep import read
from watch_allocations import validate_history


def window(rows,first,last):
    return [r for r in rows if first<=int(r["step"])<=last]


def verify_energy(accepted,stages,budgets):
    for step,a,b,c in zip(accepted,stages[::2],stages[1::2],budgets,strict=True):
        if (step["mode"]!="trbdf2" or (a["stage"],b["stage"])!=("midpoint","endpoint")
                or len({r["step"] for r in (step,a,b,c)})!=1):
            raise ValueError("Expected a matched TR-BDF2 step")
        if not all(isfinite(float(v)) for v in c.values()):
            raise ValueError("Nonfinite energy ledger")
        for key in ("held","escaped"):
            power = float(a[key+"_erg_s"])/sqrt(2)+(1-1/sqrt(2))*float(b[key+"_erg_s"])
            total = float(c["h2_"+key+"_erg"])
            # Same two-term quadrature with independently rounded weights.
            if not isfinite(power) or abs(float(step["dt_s"])*power-total)>4*ulp(total):
                raise ValueError(f"Inconsistent H2 {key} energy at step {step['step']}")


def measure(accepted,stages,budgets,first,last):
    work = summarize(accepted,first,last)
    lines = window(stages,first,last)
    ledger = window(budgets,first,last)
    verify_energy(window(accepted,first,last),lines,ledger)
    defects = [float(r[k]) for r in lines for k in ("thermal","relative")]
    if not all(isfinite(x) and x>=0 for x in defects):
        raise ValueError("Invalid coupling defect")
    total = fsum(float(r["h2_escaped_erg"]) for r in ledger)
    return dict(**work,h2_escaped_erg=total,peak_defect=max(defects),
                held_gap_erg=fsum(abs(float(r["h2_held_erg"])-float(r["h2_escaped_erg"])) for r in ledger),
                imbalance=fsum(float(r["imbalance"]) for r in ledger),
                absolute_imbalance=fsum(abs(float(r["imbalance"])) for r in ledger))


def report(folder,first,parent,trial,parent_log,trial_log):
    history = read(folder/"history.csv")
    last = int(history[-1]["step"])
    if not int(history[0]["step"])<first<last:
        raise ValueError("Need predecessor, restart and warm steps")
    data = []
    for label,root,log,time,lo in (("parent",parent,parent_log,"time_s","time_lo_s"),
                                  ("trial",trial,trial_log,"trial_s","trial_lo_s")):
        stream = StringIO(log.read_text())
        validate_history(root,stream,file_digest(root/"provenance.json"))
        stream.seek(0)
        accepted = window(csv.DictReader(stream),first,last)
        for row,state in zip(accepted,window(history,first,last),strict=True):
            if (row["step"]!=state["step"] or row["time_s"]!=state[time] or row["time_lo_s"]!=state[lo]
                    or file_digest(root/"ck"/f"ck_{int(row['step']):09d}.h5")!=state[label+"_sha"]):
                raise ValueError("Measured step differs from archived comparison")
        stages = window(read(root/"h2_stages.csv"),first,last)
        budgets = window(read(root/"conservation.csv"),first,last)
        for start in (first,first+1):
            data.append(dict(run=label,**measure(accepted,stages,budgets,start,last)))
    with (folder/"performance.csv").open("x") as stream:
        write_table(stream,data)


if __name__=="__main__":
    report(Path(sys.argv[1]),int(sys.argv[2]),*map(Path,sys.argv[3:]))
