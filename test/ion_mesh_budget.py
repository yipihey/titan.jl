"""Measure direct LW destruction and the mechanical controller at common time and mass."""
from collections import Counter
import math
from pathlib import Path
import sys

from check_ion_clock import save, verify
from check_ion_mesh import CASES, LIMIT, check, lw_alone
from check_ion_radhydro import EPS
from report_ion_clock import integrated
from report_ion_mesh import parent_values


def study(root, control, source, boundary, out, include_fine=False):
    steps, rows, costs, rejected, target = verify(control, source, boundary, LIMIT)
    history, profiles, comparisons = [], {}, []
    criteria = ("pressure", "work", "temperature", "density", "steady")
    cases = ["base", "flat", "t2"]
    if include_fine:
        cases.append("t4")
    for name in cases:
        run, parts = control, 1
        if name != "base":
            run, parts = root / name, CASES[name][0]
            remap, steps, rows, costs, rejected, end = check(run, name, control / "step-1", source, boundary)
            assert end == target
        assert (steps[-1]["time"], steps[-1]["time_lo"]) == (target, 0.)
        count = len(rows) // len(steps)
        heat = list(integrated(run, steps, rows, count))
        limits = Counter(s["criterion"] for s in steps)
        assert set(limits).issubset(criteria)
        history.append(dict(case=name, time=target, steps=len(steps), rejected=len(rejected),
                            **{k:limits[k] for k in criteria},
                            corrections=sum(s["work"] for s in steps),
                            lw_largest=sum(c["largest"] for c in costs), lw_alone=lw_alone(run, steps, costs),
                            forward_max=max(s["forward"] for s in heat)))
        parents = []
        for p in parent_values(rows[-count:], parts):
            # Use the same bounds as the remap check, including the unchanged grid.
            first = last = p["k"]
            if name != "base":
                group = remap[p["k"]-1]
                assert group["k"] == p["k"]
                first, last = group["first"], group["last"]
            children = heat[first-1:last]
            assert p["mass"] == children[-1]["mass"]
            assert all(c["forward"] >= 0 for c in children)
            parents.append(dict(case=name, **p, first=first, last=last,
                                forward_max=max(c["forward"] for c in children)))
        profiles[name] = parents
    for left, right in [("base", "t2"), ("flat", "t2"), ("t2", "t4")]:
        if right not in profiles:
            continue
        for a, b in zip(profiles[left], profiles[right], strict=True):
            assert a["k"] == b["k"] and math.isclose(a["mass"], b["mass"], rel_tol=64*EPS)
            comparisons.append(dict(left=left, right=right, k=b["k"], mass=b["mass"],
                                    pressure=(a["pressure"]-b["pressure"])/b["pressure"],
                                    h2=a["h2"]-b["h2"], velocity=a["u"]-b["u"],
                                    forward_max=max(a["forward_max"], b["forward_max"])))
    out.mkdir()
    save(out/"summary.csv", history)
    save(out/"parents.csv", [r for case in cases for r in profiles[case]])
    save(out/"differences.csv", comparisons)


if __name__ == "__main__":
    args = sys.argv[1:]
    fine = args[-1:] == ["--fine"]
    if fine:
        args.pop()
    if not __debug__ or len(args) != 5:
        raise SystemExit("Expected ROOT CONTROL SOURCE BOUNDARY NEW_OUT [--fine]")
    study(*map(Path, args), include_fine=fine)
