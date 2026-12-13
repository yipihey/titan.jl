"""Cross-check the temperature perturbations against independent endpoint replays."""
import csv
import math
import sys
from pathlib import Path


def rows(path):
    with path.open() as f:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]


def check_region(six, twelve):
    assert twelve["n"] == 12 and all(map(math.isfinite, twelve.values()))
    for k in six.keys() - {"n", "gas_rate", "conv_rate", "other_rate"}:
        assert twelve[k] == six[k], (six["step"], k)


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
                check_region(coarse[s, h], r)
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


def compare_replays(out):
    """Check the longer pilot window and the pressure projection at identical states."""
    early = rows(out/"pilot/early/thermal.csv")
    six = rows(out/"pilot/six/thermal.csv")
    assert [(r["step"], r["h"]) for r in early] == [
        (s, 2.**-k) for s in range(338, 345) for k in (12, 13)]
    original = {(r["step"], r["h"]): r for r in six}
    for r in early:
        a = original[r["step"], r["h"]]
        check_region(a, r)
        if r["h"] == 2.**-13:
            print("early", int(r["step"]), a["gas_rate"], r["gas_rate"])

    trial = rows(out/"parcel/six/thermal.csv")
    peak = rows(out/"phase/peak.csv")
    assert [(r["step"], r["h"]) for r in peak] == [
        (s, 2.**-k) for s in range(371, 376) for k in (12, 13)]
    keys = ("step", "n", "h", "time_s", "dt_s", "crossing_s", "T1_K", "T2_K",
            "capacity_1", "capacity_2")
    for label, data in (("before", trial), ("after", peak)):
        history = {r["step"]: r for r in rows(out/"phase"/label/"history.csv")}
        for r in data:
            ref = history[r["step"]]
            assert r["T2_K"] == ref["T2_K"] and r["flux"] == ref["flux"]
            assert all(map(math.isfinite, r.values()))
            assert r["inner"] + r["outer"] == r["pair_rate"]
    parcel = {(r["step"], r["h"]): r for r in trial}
    for r in peak:
        a = original[r["step"], r["h"]]
        b = parcel[r["step"], r["h"]]
        assert all(a[k] == b[k] == r[k] for k in keys)
        if r["h"] == 2.**-13:
            print("peak", int(r["step"]), a["gas_rate"], b["gas_rate"], r["gas_rate"])


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare_replays(Path(sys.argv[2]))
        sys.exit()
    here, out = map(Path, sys.argv[1:])
    for name, ref in (("pilot", "balance.csv"), ("opacity", "trial.csv"),
                      ("parcel", "adiabat_trial.csv")):
        audit(here, out, name, ref)
