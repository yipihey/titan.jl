"""Verify clocks and distinguish ledger drift from line closure in curvature trials."""
import csv
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from cloud_prefix import valid_advance
from graded_timestep import read


def stamp(r):
    return float(r["time"]),float(r["time_lo"])


def summarize(folder,archive=None,*,prefix=None):
    inputs = read(folder/"inputs.csv")
    start = stamp(inputs[0])
    first = int(inputs[0]["step"])
    if [int(r["step"]) for r in inputs]!=list(range(first,first+len(inputs))):
        raise ValueError("Broken input sequence")
    if archive is not None:
        saved = {r["step"]:r for r in read(archive/"conservation.csv")}
    steps = read(folder/"steps.csv")
    labels = ("control","loose","tight")
    if prefix is not None:
        steps = prefix + steps
        labels = ("control","loose")
    trials = groupby(steps,key=lambda r:r["label"])
    for label,(name,group) in zip(labels,trials,strict=True):
        rows = list(group)
        if label!=name:
            raise ValueError("Unexpected trial sequence")
        t = start
        for i,r in enumerate(rows,first+1):
            if (int(r["step"])!=i or not valid_advance(t,stamp(r),float(r["dt_used"]))
                    or not all(isfinite(float(v)) for k,v in r.items() if k!="label")
                    or not 0<=float(r["closure"])<=1e-6):
                raise ValueError("Invalid replay clock or closure")
            t = stamp(r)
        if label=="control":
            if ([stamp(r) for r in rows[:-1]]!=[stamp(r) for r in inputs[1:-1]]
                    or not stamp(inputs[-2])<t<stamp(inputs[-1]) or t[1]!=0.):
                raise ValueError("Invalid control prefix or output time")
            target = t
            if archive is not None:
                for r in rows[:-1]:
                    original = saved[r["step"]]
                    if (r["imbalance"]!=original["imbalance"] or
                            r["held_erg"]!=original["h2_held_erg"] or
                            r["escaped_erg"]!=original["h2_escaped_erg"]):
                        raise ValueError("Changed energy ledger")
        if t!=target:
            raise ValueError("Different physical endpoints")
        def total(key):
            return fsum(float(r[key]) for r in rows)
        energy = total("escaped_erg")
        if energy<=0:
            raise ValueError("Expected net H₂ escape")
        summary = dict(label=label,seconds=fsum((*target,-start[0],-start[1])),steps=len(rows),
                   newton=int(total("niters")),gmres=int(total("gmres")),
                   transfers=int(total("transfers")),escaped_erg=energy,
                   drift=total("imbalance")/energy,
                   unsigned=fsum(abs(float(r["imbalance"])) for r in rows)/energy,
                   coupling=fsum(abs(float(r["escaped_erg"])-float(r["held_erg"]))
                                 for r in rows)/energy)
        if prefix is None:
            summary.update(wall_s=total("wall"),compile_s=total("compile"))
        yield summary


if __name__=="__main__":
    data = list(summarize(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
