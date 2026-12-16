"""Summarize warmed pairs with identical inputs and alternating execution order."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

from check_ion_clock import save
from check_ion_radhydro import TOL


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def compare(folder):
    cases=rows(folder/"comparison.csv")
    assert [r["name"] for r in cases]==["dark","bright","step42","step100","step123"]
    pairs=rows(folder/"times.csv")
    work=("corrections","builds","held_corrections","held_builds","retries")
    warmed=[]
    covered=[]
    for row,(name,group) in zip(cases,groupby(pairs,key=lambda r:r["name"]),strict=True):
        assert name==row["name"]
        a,b=group
        assert a["first_held"]=="false" and b["first_held"]=="true"
        for sample in (a,b):
            assert all(0<float(sample[key])<math.inf for key in ("seconds","held_seconds","bytes","held_bytes"))
            assert all(0<=float(sample[k])<math.inf for k in ("compile","held_compile"))
        assert max(float(row[k]) for k in ("score","force"))<=TOL
        assert max(float(row[k]) for k in ("change","held_change"))<=0.2
        count={key:int(row[key]) for key in work}
        assert count["builds"]==count["corrections"] and count["held_builds"]<=count["held_corrections"]
        assert 0<=count["retries"]<=count["held_builds"]
        # Keep both execution orders or neither. A single warm order
        # would confound the method with which member ran first.
        warm=all(float(s[key])==0. for s in (a,b) for key in ("compile","held_compile"))
        yield dict(name=name,warm=warm,**count,**performance((a,b)))
        if warm:
            warmed.extend((a,b))
            covered.append(count)
    assert warmed
    totals={key:sum(row[key] for row in covered) for key in work}
    yield dict(name="warm_cases",warm=True,**totals,**performance(warmed))


def performance(samples):
    sums={key:math.fsum(float(s[key]) for s in samples)
          for key in ("seconds","held_seconds","bytes","held_bytes")}
    return dict(**sums,time_saved=1-sums["held_seconds"]/sums["seconds"],
                allocation_saved=1-sums["held_bytes"]/sums["bytes"])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected MEASUREMENTS NEW_CSV")
    save(Path(sys.argv[2]),list(compare(Path(sys.argv[1]))))
