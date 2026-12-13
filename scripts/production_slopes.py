"""Reduce each production derivative ladder after checking every node and direction.

python3 -B scripts/production_slopes.py OUTPUT > summary.csv
Run production_slopes.jl to produce OUTPUT. Summarizes existing thresholds
without declaring the archived production gates passed.
"""
import csv
from itertools import pairwise
import math
from pathlib import Path
import sys


def worst(rows, metric, ladder):
    """Use the best single and adjacent-pair errors for each row, then maximize."""
    single, pair = [], []
    for node, samples in rows.items():
        errors = [abs(float(samples[h][metric])) for h in ladder]
        if not all(map(math.isfinite, errors)):
            raise ValueError("Nonfinite derivative discrepancy")
        single.append((min(errors),node))
        pair.append((min(max(a,b) for a,b in pairwise(errors)),node))
    a,i = max(single)
    b,j = max(pair)
    return dict(metric=metric,best=a,best_node=i,pair=b,pair_node=j)


def summary(path):
    cloud = (1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)
    front = (1e-2,3e-3,1e-3,3e-4,1e-4,3e-5)
    for filename,eqs,metrics,ladder in (
            ("components.csv",{6,9,13},("raw","rest","integral","smooth_face"),cloud),
            ("stencil.csv",{5},("error5","error8"),front)):
        groups = {}
        with (path/filename).open() as f:
            for row in csv.DictReader(f):
                phase,eq = float(row["phase"]),int(row.get("eq",5))
                node,h = int(row["node"]),float(row["h"])
                samples = groups.setdefault((phase,eq),{}).setdefault(node,{})
                if h in samples:
                    raise ValueError("Duplicate perturbation")
                samples[h] = row
        if set(groups)!={(p,e) for p in (0.,math.pi/2) for e in eqs}:
            raise ValueError("Wrong probe phase or equation")
        for (phase,eq),rows in sorted(groups.items()):
            required = set(ladder)
            if eq==5:
                required.add(.03)  # extra wide-spacing control excluded from both reductions
            if set(rows)!=set(range(1,102)) or any(set(r)!=required for r in rows.values()):
                raise ValueError("Incomplete production ladder")
            for metric in metrics:
                yield dict(phase=phase,eq=eq,nodes=len(rows),**worst(rows,metric,ladder))


if __name__=="__main__":
    table = list(summary(Path(sys.argv[1])))
    out = csv.DictWriter(sys.stdout,fieldnames=table[0],lineterminator="\n")
    out.writeheader()
    out.writerows(table)
