"""Summarize heat-exchange derivatives and compare the three perturbation sizes.

python3 -B test/check_pair_response.py pair.csv [other_pair.csv ...]
"""
from collections import defaultdict
import csv
import math
from pathlib import Path
import sys


def exposure(groups, name):
    """Compare the local rate to elapsed physical time over contiguous samples.

    Begin at the sample before the first positive endpoint. Omit intervals
    that cross gaps. Use accepted durations since the absolute clock rounds.
    """
    steps = [k for k, rows in groups.items() if k-1 in groups and rows[-1][name]>0]
    for first in steps:
        if first-1 in steps:
            continue
        end = first
        while end+1 in steps:
            end += 1
        intervals = [(groups[k-1][-1],groups[k][-1]) for k in range(first,end+1)]
        duration = math.fsum(b["dt_s"] for a,b in intervals)
        left = math.fsum(a[name]*b["dt_s"] for a,b in intervals)
        right = math.fsum(b[name]*b["dt_s"] for a,b in intervals)
        print(name,"steps",first,end,"duration_s",duration,
              "left sum",left,"right sum",right,"trapezoid",(left+right)/2)


def compare(path):
    groups = defaultdict(list)
    with path.open() as stream:
        for raw in csv.DictReader(stream):
            row = {key:float(value) for key,value in raw.items()}
            assert all(map(math.isfinite,row.values()))
            assert row["energy_erg"]>0 and row["crossing_s"]>0 and row["dt_s"]>0
            groups[int(raw["step"])].append(row)
    assert groups and list(groups)==sorted(groups)
    rates = ["fixed_rate","rate"]
    print(path.parent.name,len(groups),"endpoints")
    for name in rates:
        differences = [[],[]]
        for step,rows in groups.items():
            assert [r["h"] for r in rows] == [2.**-i for i in (12,13,14)]
            for field in ("time_s","dt_s","T1_K","T2_K","flux","p1","p2"):
                assert len({r[field] for r in rows})==1
            for i,(a,b) in enumerate(zip(rows,rows[1:])):
                scale = max(abs(a[name]),abs(b[name]))
                differences[i].append((abs(a[name]-b[name])/scale if scale else 0,step))
        print(name,"max fractional changes",*(max(d) for d in differences))
        print(name,"positive at finest h",[k for k,r in groups.items() if r[-1][name]>0])
        print(name,"sign changes with h",[k for k,r in groups.items() if len({v[name]>0 for v in r})>1])
        exposure(groups,name)
    def gap(r):
        parts = [r[key] for key in ("drive_rate","loss_rate","area_rate")]
        norm = sum(map(abs,parts))
        return abs(math.fsum(parts)-r["rate"])/norm if norm else abs(r["rate"])
    all_rows = [r for rows in groups.values() for r in rows]
    print("max condition",max(r["condition"] for r in all_rows),
          "max linear residual",max(r["closure"] for r in all_rows),
          "max normalized rate gap",max(map(gap,all_rows)))


if __name__=="__main__":
    for file in sys.argv[1:]:
        compare(Path(file))
