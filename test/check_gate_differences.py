"""Report worst rows on the original derivative grids and their full spacing curves."""
import csv
from collections import defaultdict
import math
from pathlib import Path
import sys


def report(path, isolate=False):
    cases = defaultdict(lambda: defaultdict(dict))
    with path.open() as stream:
        for r in csv.DictReader(stream):
            key = (r["fixture"],float(r["phase"]),int(r["eq"]))
            point = cases[key][int(r["node"])]
            h = float(r["h"])
            if h in point or not all(math.isfinite(float(v)) for k,v in r.items() if k != "fixture"):
                raise ValueError("Duplicate or invalid sample")
            point[h] = r
    expected = {(label,p,eq) for p in (0., math.pi/2)
                for label,eq in (("cloud",6),("cloud",9),("cloud",13),("ion",5))}
    if isolate:
        expected = {(label,p,eq) for p in (0.,math.pi/2)
                    for label in ("E","T","rho") for eq in (6,9,13)}
    if set(cases)!=expected:
        raise ValueError("Missing fixture or direction")
    for (label,phase,eq), nodes in cases.items():
        cloud = label!="ion"
        ladder = [float(f"{m}e-{e}") for e in range(1,12) for m in (3,1)]
        metric = "err3" if cloud else "err5"
        primary = [10.**(-i) for i in range(3,10)] if cloud else [1e-2,3e-3,1e-3,3e-4,1e-4,3e-5]
        if set(nodes)!=set(range(1,102)):
            raise ValueError("Incomplete radial grid")
        best = {}
        for k, values in nodes.items():
            data = list(values.values())
            if len(data)!=len(ladder) or any(not math.isclose(h,float(r['h']),rel_tol=2e-15)
                    for h,r in zip(ladder,data)):
                raise ValueError("Incomplete spacing sweep")
            best[k] = min(float(r[metric]) for h,r in zip(ladder,data) if h in primary)
        worst = max(best,key=best.get)
        sequence = list(nodes[worst].values())
        original = [r for h,r in zip(ladder,sequence) if h in primary]
        pair = min(max(float(a[metric]), float(b[metric])) for a,b in zip(original,original[1:]))
        summary = dict(fixture=label,phase=phase,eq=eq,node=worst,metric=metric,
                       best=best[worst],pair=pair,
                       extended3=min(float(r["err3"]) for r in sequence),
                       extended5=min(float(r["err5"]) for r in sequence))
        yield summary, sequence


if __name__=="__main__":
    original, perturbed, out = map(Path,sys.argv[1:])
    output = list(report(original)) + list(report(perturbed,isolate=True))
    out.mkdir()
    for name,results in (("summary",[x for x,_ in output]),
                         ("curves",[r for _,series in output for r in series])):
        with (out/(name+".csv")).open("w") as stream:
            writer = csv.DictWriter(stream,fieldnames=results[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
