"""Integrate the TR-BDF2 gas row on the exact same clock for each resolution."""
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from central_h2_budget import B, GAMMA, C2
from graded_crossing import write
from graded_front import budgets, read

RATES = "advection compression convection conduction turbulent viscous line ir optical higher rest".split()


def integrate(folder):
    stages = read(folder/"stages.csv")
    work = read(folder/"substeps.csv")
    ref = [r for r in budgets(folder.parent,5) if r["k"]==120 and r["bins"]<=8]
    if len(stages)!=30 or len(work)!=15 or len(ref)!=4:
        raise ValueError("Incomplete energy study")
    for n,expected in zip((1,2,4,8),ref,strict=True):
        pairs = [r for r in stages if int(r["bins"])==n]
        steps = [r for r in work if int(r["bins"])==n]
        if len(pairs)!=2*n or len(steps)!=n:
            raise ValueError("Wrong number of accepted bins")
        for i,r in enumerate(pairs):
            tr = i%2==0
            sub = steps[i//2]
            if (int(r["bin"])!=i//2+1 or r["bin"]!=sub["bin"] or
                (r["step"],r["k"],r["thermal"])!=("4916","120","true") or
                float(r["theta"])!=(.5 if tr else 1.) or
                float(r["h"])!=(GAMMA if tr else C2)*float(sub["dt_used"]) or
                r["e"]!=r["reloaded"] or r["e0"]!=stages[0]["e0"]):
                raise ValueError("Stage mismatch")
        end = pairs[-1]
        if expected["T"]!=float(end["T"]) or expected["x"]!=float(end["x"]):
            raise ValueError("Energy replay differs from tracer replay")
        def total(field):
            return fsum(float(r[field])*(1+B if i%2==0 else 1)*
                        (float(r["h"]) if field in RATES else 1) for i,r in enumerate(pairs))
        de = total("de")
        direct = float(end["m"])*(float(end["e"])-float(end["e0"]))
        storage_gap = de-direct
        # Independent endpoint product and weighted sum both round to Float64.
        if not isfinite(de) or abs(storage_gap)>2*len(pairs)*ulp(de):
            raise ValueError("Internal energy storage failed to telescope")
        yield dict(bins=n,de=de,storage_gap=storage_gap,gas_residual=total("gas_erg"),
                   **{k:total(k) for k in RATES})


if __name__=="__main__":
    folder = Path(sys.argv[1])
    write(folder/"integrals.csv",list(integrate(folder)))
