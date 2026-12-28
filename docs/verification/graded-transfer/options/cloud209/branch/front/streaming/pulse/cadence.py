"""Separate sampling effects from differences at accepted times."""
import csv
from math import isfinite
from pathlib import Path
import sys

from compare import at, summarize, write, FIELDS


def decompose(ref, trial,fields=FIELDS):
    for rows in (ref, trial):
        if len(rows)<2 or any(a["seconds"]>=b["seconds"] for a,b in zip(rows,rows[1:])):
            raise ValueError("Expected strictly increasing clocks")
        if not all(isfinite(r[k]) for r in rows for k in ("seconds", *fields)):
            raise ValueError("Nonfinite sample")
    # Reconstruct the reference using only the trial output times.
    sampled = [dict(seconds=r["seconds"], **{k:at(ref,r["seconds"],k) for k in fields})
               for r in trial]
    for full, sparse in zip(summarize(ref,trial,fields),summarize(ref,sampled,fields),strict=True):
        key = full["field"]
        # The two interpolants on the trial grid differ most at a knot.
        node = max(abs(a[key]-b[key]) for a,b in zip(trial,sampled,strict=True))
        total, cadence = full["integral_fraction"], sparse["integral_fraction"]
        yield dict(field=key, total_abs=full["max_abs"], sampling_abs=sparse["max_abs"],
                   node_abs=node, integral_fraction=total, sampling_fraction=cadence,
                   node_fraction=total-cadence if total!="" else "")


def report(path):
    paths = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            paths.setdefault(row["label"],[]).append(
                {k:float(row[k]) for k in ("seconds", *FIELDS)})
    return [dict(baseline=base,label=label,**r)
            for base in ("reference","tight") if base in paths
            for label in ("reference","intermediate","trial") if label!=base
            for r in decompose(paths[base],paths[label])]


if __name__=="__main__":
    source, dest = map(Path, sys.argv[1:])
    write(dest,report(source))
