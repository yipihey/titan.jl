"""Verify the step 164 gas-only comparison and report solver differences."""
import csv
from pathlib import Path
import math
import sys


def check(frequency, limits):
    with limits.open(newline="") as stream:
        raw = {int(r["zone"]): r for r in csv.DictReader(stream)
               if r["step"]=="164" and r["radiation"]==r["frozen"]=="false"}
    with frequency.open(newline="") as stream:
        rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    assert len(rows) == 200 and len(raw) == 99
    for i in (0,1):
        group = rows[i::2]
        for zone, r in enumerate(group,1):
            assert all(map(math.isfinite,r.values()))
            assert r["step"] == 164 and r["zone"] == zone and r["tff"] > 0
            assert r["omega"] == i/r["tff"]
            if i == 0:
                a,tag = (raw[zone],"") if zone<100 else (raw[99],"outer_")
                for name in ("cp","gamma"):
                    assert r[name] == float(a[tag+name])
            for name in ("cp","gamma"):
                assert r[name]*r[name+"_ref"] > 0
            terms = [r[name] for name in ("base","h2","others")]
            # Each stored summand and the reference were rounded independently.
            # Allow one ulp each, including the final rounded sum.
            total = math.fsum(terms)
            assert abs(total-r["cp_ref"]) <= sum(math.ulp(v) for v in (*terms,total,r["cp_ref"]))
            if r["cp_ref"] < 0:
                assert r["base"] + r["others"] > 0 and r["h2"] < 0
        for name in ("cp","gamma"):
            bad = [int(r["zone"]) for r in group if r[name] < 0]
            err = max(abs(r[name]/r[name+"_ref"]-1) for r in group)
            print(i,name,len(bad),err)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(*map(Path,sys.argv[1:]))
