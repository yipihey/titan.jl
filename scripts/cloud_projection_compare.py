"""Pair scratch corrections with independently recorded Cauchy trials at the same Newton iterate.

Arguments are the stage trace directory, projection directory and pair anchors.
Run after both Julia commands reproduce the original checkpoints exactly.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

from cloud_boundary_work import records
from cloud_retry_cost import flag


def key(row):
    return tuple(int(row[k]) for k in ("step","solve","iteration"))


def check_search(trial):
    before = float(trial[0]["merit0"])
    if not 0<before<math.inf:
        raise ValueError("Invalid initial merit")
    for i,r in enumerate(trial,1):
        if (int(r["trial"])!=i or int(r["k"])!=int(trial[0]["k"])
                or int(r["masked"])!=int(trial[0]["masked"])
                or float(r["merit0"])!=before
                or any(float(r[k])!=float(trial[0][k]) for k in ("dt","theta"))
                or any(r[k]!=trial[0][k] for k in ("dmax","dexp","predicted"))):
            raise ValueError("Changed trial or Krylov basis metadata")
        alpha = min(1.,4/max(float(r["dexp"]),4.))*2**(1-i)
        threshold = (1.-1e-4*alpha)*before
        merit = float(r["merit"])
        good = math.isfinite(merit) and merit<before and merit<=threshold
        if (float(r["alpha"])!=alpha or float(r["threshold"])!=threshold or
                flag(r,"passed")!=good or good and i!=len(trial)):
            raise ValueError("Different damping test")
    final = trial[-1]
    passed = flag(final,"passed")
    if len(trial)>12 or not passed and len(trial)!=12:
        raise ValueError("Incomplete line search")
    return final,passed


def comparison(original,probe,filename="iterations.csv"):
    linear = {key(r):r for r in records(original/"linear.csv")}
    iterations = {key(r):r for r in records(original/"iterations.csv")}
    fallback = groupby(records(original/"cauchy.csv"),key)
    alternate = groupby(records(probe/filename),key)
    for (which,base),(other,trial) in zip(fallback,alternate,strict=True):
        if which!=other:
            raise ValueError("Unexpected fallback site")
        step,solve,it = which
        state = iterations[which]
        last = linear[which]
        base,trial = list(base),list(trial)
        before = float(base[0]["before"])
        if not 0<before<math.inf or any(float(r["before"])!=before for r in base):
            raise ValueError("Inconsistent merit")
        if (int(trial[0]["k"])!=int(last["iters"]) or int(trial[0]["masked"])!=int(last["masked"])
                or float(trial[0]["merit0"])!=before
                or any(float(trial[0][k])!=float(state[k]) for k in ("dt","theta"))):
            raise ValueError("Different initial state or Krylov basis")
        final,passed = check_search(trial)
        took = flag(base[-1],"armijo") and float(base[-1]["after"])<before
        old = float(base[-1]["after"]) if took else before
        new = float(final["merit"]) if passed else before
        yield dict(step=step,solve=solve,iteration=it,dimension=last["iters"],
                   before=before,predicted_ratio=float(final["predicted"])/before,
                   cauchy_accepted=took,cauchy_ratio=old/before,
                   trials=len(trial),passed=passed,projection_ratio=new/before,
                   improved=new<old)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original",type=Path)
    parser.add_argument("probe",type=Path)
    parser.add_argument("anchors",type=int,nargs="+")
    a = parser.parse_args()
    rows = [r for n in a.anchors for r in comparison(a.original/str(n),a.probe/str(n))]
    if not rows:
        parser.error("No shared fallback sites")
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
