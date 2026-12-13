"""Cross-check the temperature perturbations against independent endpoint replays."""
import csv
import math
import sys
from pathlib import Path


def rows(path):
    with path.open() as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def audit(archive, out, trial, source):
    with (archive/source).open() as f:
        reference = {int(r["step"]): float(r["flux"]) for r in csv.DictReader(f)
                     if int(r["zone"]) == 1}
    coarse = {}
    for label, n, start, stop in (("six", 6, 310, 377), ("twelve", 12, 345, 350)):
        data = rows(out/trial/label/"thermal.csv")
        if n == 12:
            extended = data
        pairs = [(s, 2.**-k) for s in range(start, stop+1) for k in (12, 13)]
        assert [(r["step"], r["h"]) for r in data] == pairs
        for r in data:
            s, h = r["step"], r["h"]
            assert r["n"] == n and r["flux"] == reference[s]
            assert all(map(math.isfinite, r.values()))
            assert r["inner"]+r["outer"] == r["pair_rate"]
            if n == 6:
                coarse[s, h] = r
            else:
                for k in r.keys() - {"n", "gas_rate", "conv_rate", "other_rate"}:
                    assert r[k] == coarse[s, h][k], (s, k)
    print(trial)
    for key in ("pair_rate", "conv_rate", "gas_rate", "other_rate"):
        def discrepancy(a, b):
            return abs(a-b)/max(abs(a), abs(b)) if a or b else 0.
        def compare(groups):
            errors = [(discrepancy(a, b), int(s)) for s, a, b in groups]
            return max(errors)
        step_error = compare((s, coarse[s, 2.**-12][key], coarse[s, 2.**-13][key])
                             for s in range(310, 378))
        size_error = compare((r["step"], r[key], coarse[r["step"], r["h"]][key])
                             for r in extended if r["h"] == 2.**-13)
        print(key, "max change (fraction, step) for h and shell count", step_error, size_error)


if __name__ == "__main__":
    here, out = map(Path, sys.argv[1:])
    for name, ref in (("pilot", "balance.csv"), ("opacity", "trial.csv"),
                      ("parcel", "adiabat_trial.csv")):
        audit(here, out, name, ref)
