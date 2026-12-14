"""Check Float64 product spacing and select the recorded peak shell and group."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def check(spacing,record):
    solver = {int(r["step"]):r for r in read(record/"solver.csv")}
    budgets = {int(r["step"]):r for r in read(record/"radiation_budget.csv")}
    peaks = {}
    matched = set()
    for raw in read(spacing):
        r = {k:float(v) for k,v in raw.items()}
        step,k,g = (int(r[x]) for x in ("step","shell","group"))
        assert solver[step]["mode"]=="trbdf2" and g>1
        E,scale = r["E"],r["scale"]
        rate = 2.99792458e10*r["kap"]
        a = rate*E
        assert a==r["absorption"]
        assert (a-r["emission"])*scale==r["exchange"]
        assert rate*math.ulp(E)*scale==r["linear"]
        assert (rate*math.nextafter(E,math.inf)-a)*scale==r["up"]
        assert (a-rate*math.nextafter(E,0.0))*scale==r["down"]
        budget = budgets[step]
        matched.add(step)
        if (k,g)!=(int(budget["shell"]),int(budget["group"])):
            continue
        assert step not in peaks and r["storage"]==float(budget["energy_erg"])
        gross = float(budget["gross_erg"])
        peaks[step] = dict(**raw,gross=gross,spacing_over_gross=r["linear"]/gross,
                           spacing_over_storage=r["linear"]/r["storage"])
    assert matched and set(peaks)==matched==set(range(min(matched),max(matched)+1))
    writer = csv.DictWriter(sys.stdout,fieldnames=next(iter(peaks.values())),lineterminator="\n")
    writer.writeheader()
    writer.writerows(peaks.values())


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:]))
