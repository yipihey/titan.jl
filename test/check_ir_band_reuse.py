"""Compare raw results for the same five-colour assemblies in two processes."""
import csv
from pathlib import Path
from statistics import median
import sys


def load(path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    result = {(int(r["step"]),int(r["solve"]),r["theta"],int(r["sample"])):r for r in rows}
    assert len(result)==len(rows)>0
    return result


def compare(direct, reuse):
    a,b = load(direct),load(reuse)
    assert a.keys()==b.keys()
    for stage in sorted({k[:3] for k in a}):
        keys = sorted(k for k in a if k[:3]==stage)
        assert [k[3] for k in keys]==list(range(1,6))
        digests = {table[k]["digest"] for k in keys for table in (a,b)}
        assert len(digests)==1 and len(next(iter(digests)))==64
        for k in keys:
            assert a[k]["calls"]==b[k]["calls"]=="5"
            assert a[k]["hits"]=="0" and b[k]["hits"]=="4"
        baseline,trial = (median(float(t[k]["time"]) for k in keys) for t in (a,b))
        print(*stage, f"direct {baseline:.6f} s, reuse {trial:.6f} s, reduction {1-trial/baseline:.2%}")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Enable assertions and supply DIRECT.csv REUSE.csv")
    compare(*map(Path, sys.argv[1:]))
