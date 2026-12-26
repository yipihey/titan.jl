"""Verify and summarize the paired quarter-step convergence experiment at step 488."""
import csv
from math import fsum, isfinite
from pathlib import Path
import sys

from graded_timestep import read, budget

FACTORS = {"control": (1,1), "newton": (10,1), "line": (1,10), "both": (10,10)}


def measure(folder,reference):
    stages = read(folder/"stages.csv")
    endpoints = read(folder/"endpoints.csv")
    schedule = [r for r in read(reference/"substeps.csv") if int(r["bins"])==4]
    control = [r for r in read(reference/"convection.csv") if int(r["bins"])==4]
    if ([int(r["bin"]) for r in schedule]!=[1,2,3,4] or len(control)!=4 or len(stages)!=16 or len(endpoints)!=4 or
            {r["label"] for r in endpoints} != FACTORS.keys()):
        raise ValueError("Incomplete experiment")
    for label,(n,h) in FACTORS.items():
        end, = [r for r in endpoints if r["label"]==label]
        rows = [r for r in stages if r["label"]==label]
        for r in [end,*rows]:
            if (float(r["newton"]),float(r["line"]))!=(1e-6/n,1e-6/h):
                raise ValueError("Wrong tolerance")
            if not all(isfinite(float(v)) for k,v in r.items() if k not in ("label","tr_loss","end_loss")):
                raise ValueError("Non-finite record")
        for r,s,c in zip(rows,schedule,control,strict=True):
            if label=="control" and any(r[key]!=c[key] for key in r.keys() & c.keys()):
                raise ValueError("Control transport differs")
            if any(int(r[key])<=0 for key in ("niters","gmres","transfers")):
                raise ValueError("Invalid work count")
            if any(float(r[key])!=float(s[key]) for key in ("bin","time_s","time_lo_s","dt_used")):
                raise ValueError("Mismatched clock")
            if label=="control" and any(float(r[k])!=float(s[k]) for k in
                                         ("niters","gmres","escaped_erg","imbalance")):
                raise ValueError("Production replay differs")
        for field,col in (("x","xH2"),("rho","rho"),("T","T")):
            if rows[0]["initial_"+field]!=control[0]["initial_"+field]:
                raise ValueError("Wrong starting state")
            if any(a["final_"+field]!=b["initial_"+field] for a,b in zip(rows,rows[1:])):
                raise ValueError("Discontinuous central history")
            if rows[-1]["final_"+field]!=end[col]:
                raise ValueError("Endpoint differs")
        if label=="control" and any(float(end[k]) for k in ("max_rho","max_T","max_xH2")):
            raise ValueError("Wrong control")
        def total(key):
            return fsum(float(r[key]) for r in rows)
        def count(key):
            return sum(int(r[key]) for r in rows)
        tracer = budget(rows)
        escape = total("escaped_erg")
        if escape<=0:
            raise ValueError("Expected net cooling")
        # The ledger books escaping power. Substitute held gas losses only
        # for attribution, keeping the original imbalance as the criterion.
        line_delta = fsum(float(r["escaped_erg"])-float(r["held_erg"]) for r in rows)
        yield dict(**end,niters=count("niters"),gmres=count("gmres"),transfers=count("transfers"),
                   warm_last3_s=fsum(float(r["wall_s"]) for r in rows[1:]),
                   escaped_erg=escape,imbalance=total("imbalance")/escape,
                   absolute=fsum(abs(float(r["imbalance"])) for r in rows)/escape,
                   line_delta=line_delta/escape,other=(total("imbalance")-line_delta)/escape,
                   delta_x=tracer["delta_x"],closure_x=tracer["closure_x"])


if __name__=="__main__":
    rows = list(measure(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
