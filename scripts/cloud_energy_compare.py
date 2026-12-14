"""Compare two projected searches at identical points in exact Newton replays.

Arguments are the original trace directory, a directory with individual
energy probe replays and their pair anchors. Each anchor needs both
completed steps. Unaccepted trials do not advance the solution.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_projection_compare import comparison, key, records
from cloud_retry_cost import flag


def observations(probe,name):
    evaluations = (r for r in records(probe/f"{name}.csv") if math.isfinite(float(r["merit"])))
    measured = {}
    budgets = {}
    for r,x in zip(evaluations,records(probe/f"{name}.csv.rows.csv"),strict=True):
        if key(x)!=key(r) or x["trial"]!=r["trial"]:
            raise ValueError("Mismatched residual evaluation")
        if not all(math.isfinite(float(x[k])) for k in
                   ("gas_before","gas_after","raw_change","discrepancy","value")):
            raise ValueError("Nonfinite residual observation")
        site = key(x)
        if budgets.setdefault(site,x["gas_before"])!=x["gas_before"]:
            raise ValueError("Different starting budget")
        if flag(r,"passed"):
            measured[site] = x["gas_after"]
    return budgets,measured


def checked(original,probe,name):
    budgets,measured = observations(probe,name)
    for site in comparison(original,probe,f"{name}.csv"):
        x = measured.get(key(site))
        if (x is not None)!=site["passed"]:
            raise ValueError("Missing accepted trial")
        yield site,budgets.get(key(site)),x


def paired(original,probe):
    for (base,u,a),(trial,v,b) in zip(checked(original,probe,"original"),
                                      checked(original,probe,"energy"),strict=True):
        if key(base)!=key(trial) or base["before"]!=trial["before"]:
            raise ValueError("Unmatched fallback")
        if u is not None and v is not None and u!=v:
            raise ValueError("Different starting budget")
        yield dict(step=base["step"],solve=base["solve"],iteration=base["iteration"],
                   cauchy=base["cauchy_ratio"],ordinary=base["projection_ratio"],
                   penalized=trial["projection_ratio"],ordinary_passed=base["passed"],
                   penalized_passed=trial["passed"],ordinary_trials=base["trials"],
                   penalized_trials=trial["trials"],gas_before=u or v,
                   ordinary_gas=a,penalized_gas=b)


if __name__=="__main__":
    original,probe = map(Path,sys.argv[1:3])
    data = [r for k in sys.argv[3:] for r in paired(original/k,probe/k)]
    if not data:
        raise ValueError("No paired records")
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
