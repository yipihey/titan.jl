"""Verify stored reaction and energy changes and separate two sources of a shell mean difference."""
import csv
import math
from pathlib import Path
import sys

from check_ion_clock import save
from check_ion_flow import material
from check_ion_mesh import BAND, check
from check_ion_radhydro import EPS, TOL, table
from report_ion_clock import integrated

CHANNELS = ("neutral", "electron", "negative", "positive", "hd", "lw")


def crosscheck(path, steps, rows, start, indices):
    series = {k: [] for k in indices}
    prior = {k: material(start[k-1])["h2"] for k in indices}
    with path.open() as stream:
        source = csv.DictReader(stream)
        for step in steps:
            for k in indices:
                r = {key: float(v) for key, v in next(source).items()}
                cell = rows[(step["step"]-1)*len(start)+k-1]
                assert r["k"] == cell["k"] == k
                assert all(r[key] == step[key] for key in ("step", "time", "time_lo", "dt"))
                assert all(r[key] == cell[key] for key in ("T", "rho"))
                # Two separate sums of the hydrogen inventory at the 64-epsilon
                # algebraic tolerance, plus the compression conversion.
                assert math.isclose(r["h2"], cell["h2"], rel_tol=128*EPS)
                assert abs(cell["h2"]-prior[k]-r["observed"]) <= 256*EPS
                prior[k] = cell["h2"]
                assert math.isclose(r["lw_forward"], cell["forward"], rel_tol=256*EPS)
                assert r["scale"] > 0 and abs(r["error"]) <= TOL*r["scale"]
                terms = [r[key] for key in CHANNELS]
                defect = math.fsum([*terms, r["error"], -r["observed"]])
                # Check the signed sum using the magnitudes before cancellation.
                magnitude = math.fsum(map(abs, [*terms, r["error"], r["observed"]]))
                assert abs(defect) <= 16*EPS*magnitude
                series[k].append(r)
        assert next(source, None) is None
    return series


def children(name, run, control, source, boundary, rates):
    remap, steps, rows, _, _, target = check(run, name, control/"step-1", source, boundary)
    assert (steps[-1]["time"], steps[-1]["time_lo"]) == (target, 0.)
    start = table(run/"step-1", "start")
    indices = range(remap[BAND.start-1]["first"], remap[BAND.stop-2]["last"]+1)
    series = crosscheck(rates, steps, rows, start, indices)
    heat = list(integrated(run, steps, rows, len(start)))
    for parent in BAND:
        ref = remap[parent-1]
        lo, hi = ref["first"], ref["last"]
        total = heat[hi-1]["mass"]-heat[lo-2]["mass"]
        for k in range(lo, hi+1):
            h, rates_k = heat[k-1], series[k]
            weight = (h["mass"]-heat[k-2]["mass"])/total
            assert 0 < weight < 1
            assert h["k"] == k
            yield dict(case=name, parent=parent, time=target, weight=weight,
                       initial=material(start[k-1])["h2"], **h,
                       **{key:math.fsum(r[key] for r in rates_k) for key in CHANNELS},
                       max_logratio=max(abs(r["logratio"]) for r in rates_k),
                       gross_three=math.fsum(r["three_forward"] for r in rates_k),
                       reaction_defect=math.fsum(r["error"] for r in rates_k),
                       abs_defects=math.fsum(abs(r["error"]) for r in rates_k),
                       max_scaled=max(abs(r["error"])/r["scale"] for r in rates_k))


def split(cells):
    # The symmetric identity is exact for any two weighted means.
    # Same-index children do not cover identical enclosed mass intervals.
    for k in BAND:
        a,b = [[r for r in cells if r["case"] == name and r["parent"] == k]
               for name in ("flat", "t2")]
        assert len(a) == len(b) == 2 and a[-1]["time"] == b[-1]["time"]
        assert math.isclose(a[-1]["mass"], b[-1]["mass"], rel_tol=64*EPS)
        for key in ("initial", "h2", "T", "compression", "viscosity", "line", "group3", "forward"):
            left, right = (math.fsum(r["weight"]*r[key] for r in items) for items in (a,b))
            delta = left-right
            weights = math.fsum((x["weight"]-y["weight"])*(x[key]+y[key])/2 for x,y in zip(a,b))
            values = [(x[key]-y[key])*(x["weight"]+y["weight"])/2 for x,y in zip(a,b)]
            scale = math.fsum(r["weight"]*abs(r[key]) for r in a+b)
            assert abs(math.fsum([weights, *values, -delta])) <= 8*EPS*scale
            yield dict(parent=k, key=key, flat=left, t2=right, delta=delta,
                       weights=weights, inner=values[0], outer=values[1])


def study(root, control, source, boundary, rates, out):
    cells = [r for name in ("flat", "t2")
             for r in children(name, root/name, control, source, boundary, rates/(name+".csv"))]
    out.mkdir()
    save(out/"children.csv", cells)
    save(out/"split.csv", list(split(cells)))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 7:
        raise SystemExit("Expected RUNS CONTROL SOURCE BOUNDARY REACTIONS NEW_OUT")
    study(*map(Path, sys.argv[1:]))
