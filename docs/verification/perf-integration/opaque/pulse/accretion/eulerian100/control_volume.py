"""Inward flow through fixed shells. Report energies per gram entering the band."""
import csv
from math import fsum, isclose
from pathlib import Path
import sys

from compare import rows
from shell_summary import TERMS, integrate, load

SOURCES = [x for x in TERMS if x != "advect"]


def sample(rates, flux, step, lo, hi, reference):
    shells = range(lo, hi+1)
    f = [flux[k, step] for k in shells]
    r = [rates[k, step] for k in shells]
    if not f or any(x["dm"] <= 0 or max(x["inner"], x["outer"]) >= 0 for x in f):
        raise ValueError("expected inward flow through positive shell masses")
    for a, b in zip(f, f[1:]):
        if (a["outer"], a["e_outer"]) != (b["inner"], b["e_inner"]):
            raise ValueError("inconsistent shared face")
    mi, mo = -f[-1]["outer"], -f[0]["inner"]
    ei = mi*(f[-1]["e_outer"]-reference)
    eo = mo*(f[0]["e_inner"]-reference)
    # Convert the specific derivative to an extensive one via d(me)=m de+e dm.
    terms = [x["dm"]*y["advect"] + (y["e"]-reference)*(x["inner"]-x["outer"])
             for x, y in zip(f, r)]
    # Allow roundoff from summing the two fluxes in each shell.
    scale = fsum((abs(x["inner"])+abs(x["outer"]))*abs(y["e"]-reference)
                 + abs(x["dm"]*y["advect"]) for x, y in zip(f, r))
    if not isclose(fsum(terms), ei-eo, abs_tol=64*sys.float_info.epsilon*scale, rel_tol=0):
        raise ValueError("advective power mismatch")
    mass = fsum(x["dm"] for x in f)
    energy = fsum(x["dm"]*(y["e"]-reference) for x, y in zip(f, r))
    powers = {key: fsum(x["dm"]*y[key] for x, y in zip(f, r)) for key in SOURCES}
    return mass, energy, dict(mi=mi, mo=mo, ei=ei, eo=eo, **powers)


def budget(rates, flux, solver, lo, hi, start, end, stride=1):
    ref = rates[lo, start]["e"]
    m0, u0, a = sample(rates, flux, start, lo, hi, ref)
    sums = dict.fromkeys(a, 0.)
    for first in range(start, end, stride):
        last = min(first+stride, end)
        dt = fsum(solver[s] for s in range(first+1, last+1))
        m, u, b = sample(rates, flux, last, lo, hi, ref)
        for key in sums:
            sums[key] += dt/2*(a[key]+b[key])
        a = b
    mi, mo, ei, eo = (sums.pop(key) for key in ("mi","mo","ei","eo"))
    sources = {k: x/mi for k, x in sums.items()}
    stored = (u-u0)/mi
    boundary = (ei-eo)/mi
    return dict(lo=lo, hi=hi, start=start, end=end, stride=stride, incoming_g=mi,
                out_in=mo/mi, mass_gap=((m-m0)-(mi-mo))/mi,
                exit_minus_entry=eo/mo-ei/mi, stored=stored, boundary=boundary,
                **sources, remainder=stored-boundary-fsum(sources.values()))


if __name__ == "__main__":
    root, archive = map(Path, sys.argv[1:3])
    rates, flux, changes = [load(root/(name+".csv")) for name in ("rates","flux","changes")]
    solver = {int(r["step"]): float(r["dt_s"]) for r in rows(archive/"solver.csv")}
    start, end = map(int, sys.argv[3:])
    for k in range(133,149):
        integrate(rates, changes, solver, k, start, end)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    for lo, hi in [(146,148),(144,145),(134,143),(133,133),(133,148)]:
        for stride in (1,2):
            row = budget(rates, flux, solver, lo, hi, start, end, stride)
            if lo == 146 and stride == 1:
                writer.writerow(row)
            writer.writerow([f"{x:.10g}" for x in row.values()])
