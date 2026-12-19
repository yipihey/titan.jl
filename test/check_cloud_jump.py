"""Verify paired nodal potential replays against a 256-bit direct difference."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        data = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
    assert [(r["step"],r["zone"]) for r in data] == [
        (s,j) for s in range(310,378) for j in range(1,6)]
    assert all(all(map(math.isfinite,r.values())) for r in data)
    return data


def compare(before,after):
    for a,b in zip(before,after,strict=True):
        assert all(a[k]==b[k] for k in ("step","zone","ref","mdot","work"))
        # About a dozen operations, with modest cancellation on these
        # samples. Check the final potential difference against 256 bits.
        assert math.isclose(b["jump"], b["ref"], rel_tol=32*sys.float_info.epsilon)
    for data in (before,after):
        for j in range(1,6):
            subset = [r for r in data if r["zone"]==j]
            def peak(metric):
                row = max(subset,key=metric)
                return metric(row),int(row["step"])
            err = peak(lambda r:abs(r["jump"]-r["ref"])/abs(r["ref"]))
            heating = peak(lambda r:abs(r["bias"]))
            print("face",j,"relative jump error",err,"absolute specific heating error",heating)


if __name__ == "__main__":
    compare(*(read(Path(path)) for path in sys.argv[1:]))
