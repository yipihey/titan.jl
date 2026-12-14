"""Audit the retry-free paired Run 56 experiment against a verified prefix."""
import csv
import math
from pathlib import Path
import sys
import tomllib


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def check(root, prefix, experiment):
    tol = tomllib.loads((root / "config.toml").read_text())["solver"]["h2_coupling_tol"]
    solver = {r["step"]: r for r in read(prefix / "solver.csv")}
    budgets = {r["step"]: r for r in read(prefix / "conservation.csv")}
    stages = {(r["step"], r["stage"]): r for r in read(prefix / "h2_stages.csv")}
    cases = read(experiment / "comparison.csv")
    trace = iter(read(experiment / "iterations.csv"))
    steps = list(dict.fromkeys(r["step"] for r in cases))
    assert steps and [(r["step"], r["trial"]) for r in cases] == [
        (k, trial) for k in steps for trial in ("false", "true")]
    for case in cases:
        k, trial = case["step"], case["trial"]
        baseline = trial == "false"
        live = solver[k]
        assert case["matched"] == "true" and int(case["rejections"]) == 0
        for key in ("time_s", "time_lo_s", "dt"):
            assert float(case[key]) == float(live["dt_s" if key == "dt" else key])
        if baseline:
            assert case["exact"] == "true"
            assert float(case["escaped_erg"]) == float(budgets[k]["h2_escaped_erg"])
            assert float(case["imbalance"]) == float(budgets[k]["imbalance"])
            assert int(case["gmres"]) == int(live["gmres"])
            assert int(case["niters"]) == int(live["newton"])
            assert int(case["transfers"]) == int(live["h2_transfers"]) + int(live["h2_reuses"])
        for key in ("escaped_erg", "imbalance", "max_dT", "max_drho", "max_dx", "max_du", "max_pop"):
            assert math.isfinite(float(case[key]))
        gmres = newton = used = 0
        for name, theta in (("midpoint", 0.5), ("endpoint", 1.)):
            mixed = "false"
            for i in range(1, int(case[name])+1):
                r = next(trace)
                assert (r["step"], r["trial"], float(r["theta"]), int(r["iteration"])) == (k, trial, theta, i)
                assert r["mixed_input"] == mixed
                assert abs(float(r["signed"])) == float(r["thermal"])
                allowed = all(0 <= float(r[key]) <= tol for key in ("relative", "thermal"))
                final = i == int(case[name])
                assert (r["accept"] == "true") == final == (allowed and mixed == "false")
                mixed = r["mixed_next"]
                if mixed == "true":
                    assert not baseline and i > 1 and not allowed
                    used += 1
                gmres += int(r["gmres"])
                newton += int(r["niters"])
            if baseline:
                stage = stages[k, name]
                assert int(stage["solves"]) == int(case[name])
                for key in ("relative", "thermal"):
                    assert float(r[key]) == float(stage[key])
        assert gmres == int(case["gmres"]) and newton == int(case["niters"])
        assert int(case["transfers"]) == int(case["midpoint"]) + int(case["endpoint"]) + 2
        print(k, trial, used, newton, gmres, case["transfers"])
    assert next(trace, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(*map(Path, sys.argv[1:]))
