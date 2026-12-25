"""Compare accepted intervals, H2 stage integrals and full endpoint states."""
from collections import Counter
from math import fsum, isclose
from pathlib import Path
from statistics import median
import sys

from cloud_prefix import file_digest
from compare_cloud_states import compare
from graded_branch_report import read, verify_energy, window
from graded_crossing import write
from refinement_cost import remaining, stamp


def checkpoint(root, step):
    return root/"ck"/f"ck_{step:09d}.h5"


def measure(root, label, first, last):
    def rows(name):
        return window(read(root/(name+".csv")),first+1,last)
    accepted = rows("solver")
    ledger = rows("conservation")
    verify_energy(accepted,rows("h2_stages"),ledger)
    errors = [r for r in rows("step_errors") if r["accepted"]=="true"]
    diag = [r for r in read(root/"diagnostics.csv") if first <= float(r["step"]) <= last]
    if len(diag)!=len(accepted)+1 or float(diag[0]["step"])!=first:
        raise ValueError("Missing initial or intermediate diagnostic")
    origin = stamp(diag[0],"time")
    shocks = []
    for i,a,b,s,e in zip(range(first+1,last+1),diag[:-1],diag[1:],accepted,errors,strict=True):
        if (i != float(b["step"]) or i != int(s["step"]) or i != int(e["step"])
                or stamp(s,"time") != stamp(b,"time") or float(s["dt_s"]) != float(e["dt_s"])):
            raise ValueError("Different accepted histories")
        if float(a["R_accretion_shock"]) != float(b["R_accretion_shock"]):
            shocks.append(dict(label=label,step=i,old=float(a["R_accretion_shock"]),
                               new=float(b["R_accretion_shock"]),lower=remaining(origin,stamp(a,"time")),
                               upper=remaining(origin,stamp(b,"time"))))
    dt = [float(r["dt_s"]) for r in accepted]
    end = stamp(diag[-1],"time")
    seconds = remaining(origin,end)
    if min(dt)<=0 or not isclose(fsum(dt),seconds,rel_tol=1e-14):
        raise ValueError("Interval mismatch")
    counts = Counter(e["family"] for e in errors)
    def total(items, key):
        return fsum(float(r[key]) for r in items)
    summary = dict(label=label,first=first,last=last,steps=len(dt),seconds=seconds,
                   mean_dt=seconds/len(dt),median_dt=median(dt),min_dt=min(dt),max_dt=max(dt),
                   rejected_newton=total(accepted,"rejected_newton"),rejected_error=total(accepted,"rejected_error"),
                   transfers=total(accepted,"h2_transfers"),escaped_erg=total(ledger,"h2_escaped_erg"),
                   held_erg=total(ledger,"h2_held_erg"),imbalance_erg=total(ledger,"imbalance"),
                   abs_imbalance_erg=fsum(abs(float(r["imbalance"])) for r in ledger),
                   start_hash=file_digest(checkpoint(root,first)),end_hash=file_digest(checkpoint(root,last)))
    return (origin,end),summary,shocks,[dict(label=label,family=k,count=v) for k,v in sorted(counts.items())]


def main(control, trial, first, last, stop, out):
    a,x,s,p = measure(control,"control",first,last)
    b,y,t,q = measure(trial,"trial",first,stop)
    if a != b:
        raise ValueError("Different physical intervals")
    initial = compare(checkpoint(control,first),checkpoint(trial,first),chemistry_factor=4)
    if any(r["changed"] for r in initial):
        raise ValueError("Different initial states")
    states = list(compare(checkpoint(control,last),checkpoint(trial,stop),chemistry_factor=4))
    out.mkdir()
    write(out/"summary.csv",[x,y])
    write(out/"limits.csv",p+q)
    if s or t:
        write(out/"shocks.csv",s+t)
    write(out/"state.csv",states)


if __name__ == "__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]),*map(int,sys.argv[3:6]),Path(sys.argv[6]))
