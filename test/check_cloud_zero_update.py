"""Audit zero-increment snapshots against archived compositions.

python3 -B test/check_cloud_zero_update.py RUN PIN ORIGINAL [CANDIDATE]
"""
from collections import defaultdict
import math
from pathlib import Path
import sys

from check_radiation_trace import rows
from cloud_prefix import pinned_provenance
from compare_cloud_states import read, shell_volume

KEYS = ("mass","energy","pressure","density","T","speed","species","radiation")


def old_map(a,b):
    # Original evaluation order in 900a318f, for interior initial data.
    neutral = 1.-a-b
    if min(a,b,neutral)<1e-300:
        raise ValueError("Needs a separate test of the trace floor")
    inverse = 1./(neutral+a+b)
    return a*inverse,b*inverse


def validate(path,steps):
    changes = defaultdict(list)
    if (path/"changes.csv").exists():
        for row in rows(path/"changes.csv"):
            changes[int(row["step"]),row["key"]].append(row)
    summary = rows(path/"summary.csv")
    if [(int(s["step"]),s["key"]) for s in summary] != [(i,k) for i in steps for k in KEYS]:
        raise ValueError("Incomplete step coverage")
    for s in summary:
        key = int(s["step"]),s["key"]
        values = changes.get(key,[])
        diff = [abs(float(v["after"])-float(v["before"])) for v in values]
        if len(diff)!=int(s["count"]) or max(diff,default=0.)!=float(s["change"]):
            raise ValueError("Inconsistent summary")
    if sum(int(s["count"]) for s in summary)!=sum(map(len,changes.values())):
        raise ValueError("Unexpected changes")
    return changes


def check(root,pin,original,candidate=None):
    steps = range(329)
    pinned_provenance(root,pin,steps)
    data = validate(original,steps)
    if candidate is not None and validate(candidate,steps):
        raise ValueError("Nonzero trial change")
    if any(k not in ("species","energy","pressure") for _,k in data):
        raise ValueError("Unrelated row changed")
    for i in steps:
        _,_,state = read(root/"ck"/f"ck_{i:09d}.h5",include_h2=False)
        predicted = []
        for k in range(len(state["T"])):
            for j in (1,3,5):
                a,b = (state[f"x_chem_{s}"][k] for s in (j,j+1))
                for component,(v,w) in enumerate(zip((a,b),old_map(a,b)),j):
                    if v!=w:
                        predicted.append((k+1,component,v,w))
        exported = [(int(v["k"]),int(v["component"]),float(v["before"]),float(v["after"]))
                    for v in data.get((i,"species"),[])]
        if predicted!=exported:
            raise ValueError(f"Simplex discrepancy at step {i}")
        zones = {k for k,*_ in predicted}
        # A response-coordinate round trip can perturb the EOS even
        # if the trial composition was unchanged. Count separately.
        def residual(key):
            return sum(float(v["after"])!=float(v["composition_only"])
                       for v in data.get((i,key),[]))
        if not zones and not any((i,k) in data for k in ("energy","pressure")):
            continue
        def energy(v):
            k = int(v["k"])-1
            dm = state["rho"][k]*shell_volume(state["r"][k],state["r"][k+1])
            return dm*(float(v["after"])-float(v["before"]))
        amounts = [energy(v) for v in data.get((i,"energy"),[])]
        yield dict(step=i,fractions=len(predicted),zones=len(zones),energy_cells=len(amounts),
                   pressure_cells=len(data.get((i,"pressure"),[])),
                   residual_energy=residual("energy"),residual_pressure=residual("pressure"),
                   signed_erg=math.fsum(amounts),absolute_erg=math.fsum(map(abs,amounts)))


if __name__=="__main__":
    import csv
    results = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
