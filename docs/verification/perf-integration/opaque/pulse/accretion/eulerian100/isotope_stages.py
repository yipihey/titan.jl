"""Separate isotope residuals from drift already present at a stage's input."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

from compare import rows
from isotope_inventory import A
from profiles import MSUN

GAMMA = 2-math.sqrt(2.)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))


def reduce_stage(data):
    if [int(r["k"]) for r in data]!=list(range(1,101)):
        raise ValueError("missing or duplicate zones")
    if len({r["h_s"] for r in data})!=1:
        raise ValueError("mixed stage durations")
    if not all(math.isfinite(float(x)) for r in data for k,x in r.items() if k!="stage"):
        raise ValueError("nonfinite stage")
    if any(float(r["mass_g"])<=0 or float(r["h_s"])<=0 or float(r["d"])<0 for r in data):
        raise ValueError("inadmissible isotope stage")
    def total(key):
        return math.fsum(float(r["mass_g"])*float(r[key]) for r in data)/MSUN
    peak = max(data,key=lambda r:abs(float(r["balance"])))
    most = max(data,key=lambda r:abs(float(r["defect"])))
    return dict(h=float(peak["h_s"]),peak=int(peak["k"]),old_d=float(peak["old_d"]),
                d=float(peak["d"]),residual=float(peak["balance"]),D_residual=A[1]*float(peak["Rd"]),
                negative=sum(float(r["old_d"])<0 for r in data),
                worst=int(most["k"]),defect=float(most["defect"]),inventory=total("defect"),
                residual_Msun=total("balance"),D_Msun=A[1]*total("Rd"))


def report(stream):
    prev = None
    index = 1301
    tr = None
    for (step,tag),group in groupby(stream,lambda r:(int(r["step"]),r["stage"])):
        if step!=index or tag!=("tr" if tr is None else "bdf"):
            raise ValueError("unexpected stage sequence")
        result = reduce_stage(list(group))
        if tr is None:
            tr = result
        else:
            if not math.isclose(tr["h"],2*result["h"],rel_tol=1e-14):
                raise ValueError("unexpected TR-BDF2 coefficient")
            # Extrapolation of the TR inventory has coefficient 1+B.
            source = (1+B)*tr["residual_Msun"]+result["residual_Msun"]
            change = result["inventory"]-prev if prev is not None else None
            prev = result["inventory"]
            result.update(step_source=source,step_change=change)
            index += 1
            tr = None
        yield dict(step=step,stage=tag,**result)
    if tr is not None or prev is None:
        raise ValueError("incomplete stage pair")


if __name__=="__main__":
    writer = csv.DictWriter(sys.stdout,fieldnames="step stage h peak old_d d residual D_residual negative worst defect inventory residual_Msun D_Msun step_source step_change".split(),lineterminator="\n")
    writer.writeheader()
    for record in report(rows(Path(sys.argv[1]))):
        writer.writerow({k:f"{v:.10g}" if isinstance(v,float) else v for k,v in record.items()})
