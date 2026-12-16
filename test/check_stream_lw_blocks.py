"""Independently reconcile restrictive offline Newton experiments on Run 66."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys
import tomllib


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def fields(records, key):
    return [float(r[key]) for r in records]


def check(path, trace, tol, lagged, *, budget=8, early=frozenset()):
    """Check every recorded update. Only original coordinates can use the native trace."""
    log = rows(path/"block.csv")
    data = iter(rows(path/"shells.csv"))
    last, resolved = {}, {}
    accepted=set()
    for key, group in groupby(log, lambda v: (v["step"], v["solve"], v["start"])):
        step, solve, start = key
        assert start in ("recorded", "midpoint") and key not in last
        n = 100
        if trace is not None:
            original = rows(trace/step/"lw.csv")
            before = [r for r in original if r["solve"] == solve]
            first = before if start == "recorded" else [r for r in original if r["theta"] == "0.5"]
            assert n == len(first) == len(before)
            energy, flux = fields(first, "E"), fields(first, "flux")
        for i, r in enumerate(group):
            assert i == int(r["iter"]) and r["lagged"] == lagged
            assert i == 0 or status == "update"
            cells = [next(data) for _ in range(n)]
            assert all((c["step"], c["solve"], c["start"]) == key and int(c["iter"]) == i
                       and int(c["k"]) == k for k, c in enumerate(cells, 1))
            if i == 0 and trace is None:
                energy, flux = fields(cells, "E"), fields(cells, "F")
            assert i <= budget and energy == fields(cells, "E") and flux == fields(cells, "F")
            assert min(energy) > 0 and all(map(math.isfinite, energy+flux))
            if trace is not None and i == 0 and start == "recorded":
                assert fields(cells, "energy") == fields(before, "energy")
                assert fields(cells, "flux") == fields(before, "momentum")
            for col, scale in (("energy", "scale_E"), ("flux", "scale_F")):
                assert min(fields(cells, scale)) > 0
                assert max(abs(float(c[col])/float(c[scale])) for c in cells) == float(r[col])
            energy, flux = fields(cells, "trial_E"), fields(cells, "trial_F")
            assert all(map(math.isfinite, energy+flux))
            assert min(energy) == float(r["lowest"]) and energy.index(min(energy))+1 == int(r["node"])
            assert sum(v <= 0 for v in energy) == int(r["negative"])
            small = max(float(r[k]) for k in ("energy", "flux", "gap", "delta")) <= tol
            valid = small and int(r["failures"]) == 0
            # Only first-pass prediction records explicitly validated
            # by the dose experiment may replace the column-update test.
            decision=(*key,i)
            if decision in early:
                assert not small and float(r["delta"])>tol
                assert max(float(r[k]) for k in ("energy","flux","gap"))<=tol
                assert int(r["failures"])==0 and min(energy)>0
                accepted.add(decision)
                valid=True
            status = r["status"]
            assert valid == (status == "resolved")
            if not valid:
                assert status == ("infeasible_direction" if min(energy) <= 0
                                  else "budget" if i == budget else "update")
        assert status != "update"
        last[key] = r
        if status == "resolved":
            resolved[key] = cells
    assert next(data, None) is None
    assert accepted==early
    return log, last, resolved


def audit(run, trace, direct, frozen, split):
    tolerance = tomllib.loads((run/"config.toml").read_text())["solver"]["newton_tol"]
    a, ends, reference = check(direct, trace, tolerance, "false")
    _, lag, _ = check(frozen, trace, tolerance, "true")
    b, fast, candidates = check(split, trace, tolerance, "false")
    assert ends.keys() == fast.keys() == lag.keys()
    assert len(ends) == 3*len(rows(trace/"verified.csv"))
    assert reference and reference.keys() == candidates.keys()
    for key in reference:
        for col in ("E", "F"):
            xs, ys = fields(reference[key], col), fields(candidates[key], col)
            distance = max(abs(x-y) for x, y in zip(xs, ys, strict=True))/max(map(abs, xs))
            assert distance <= tolerance
            print(key, col, distance)
    measures = rows(split/"comparison.csv")
    for r, s, m in zip(a, b, measures, strict=True):
        assert all(r[k] == s[k] for k in ("step", "theta", "solve", "iter", "start", "status"))
        assert all(r[k] == m[k] for k in ("step", "theta"))
        assert 0 <= float(m["maximum_error"]) <= float(m["row_error"]) <= 2*201*sys.float_info.epsilon
    for label in ("s", "bytes"):
        pair = [sum(fields(measures, method+"_"+label)) for method in ("direct", "split")]
        print(label, *pair, "ratio", pair[0]/pair[1])
    print("Matrix comparisons", len(measures), "largest scaled row difference", max(fields(measures,"row_error")))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 6:
        raise SystemExit("Enable assertions and supply RUN TRACE DIRECT FROZEN SPLIT")
    audit(*map(Path, sys.argv[1:]))
