"""Separate a change of solver from a change of accepted times around Run 93 step 426."""
from pathlib import Path
import sys

from check_exchange_install import compare, file_digest, require, rows, save, spectrum
from check_native_surface_window import solution
from cloud_prefix import INPUTS


def check(root, out):
    pair = root/"pair"
    for name in (*INPUTS, "ck/ck_000000425.h5", "ck/ck_000000426.h5"):
        require(file_digest(pair/name) == file_digest(root/"late"/name), "Different run "+name)
    end = {"original": pair/"ck/ck_000000427.h5"}
    work, budgets, profiles = [], [], []
    for name in ("candidate", "split"):
        case = root/name/"bins-1"
        result = solution(pair, case, 425, 427, 1, control=False, final_only=name=="candidate")
        steps = list(rows(case/"steps.csv"))
        radiation = list(rows(case/"radiation_budget.csv"))
        require(len(steps) == sum(r["accepted"] for r in result) and
                [(r["step"],r["dt_s"]) for r in radiation] ==
                [(r["step"],r["dt_s"]) for r in steps], "Missing step or radiation budget")
        work.extend(dict(case=name, **r) for r in result)
        budgets.append(dict(case=name, **spectrum(case,radiation)))
        end[name] = case/f"step-{result[-1]['step']}.h5"
    for a,b in (("original","candidate"), ("original","split"), ("split","candidate")):
        profiles.extend(dict(reference=a, trial=b, **p) for p in compare(end[a], end[b]))
    out.mkdir()
    save(out/"times.csv", work)
    save(out/"groups.csv", budgets)
    save(out/"profiles.csv", profiles)


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
