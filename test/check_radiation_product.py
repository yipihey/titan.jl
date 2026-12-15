"""Measure the rounding of cκ E separately from Newton convergence.

Given archived stage traces and their independent full residual probes,
compare changing just the multiply and subtract at fixed coefficients
with changing group energies. Use exact dyadic arithmetic for the product.
The fixed-state sensitivity leaves the solver and the stored states alone.
"""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys

from check_radiation_trace import NG, budget, check_stage, conditioning, rows


def fused_exchange(r):
    exact = Fraction(r["coefficient"])*Fraction(r["energy"])
    assert float(exact)==r["absorb"]
    return float(exact-Fraction(r["emit"]))


def sensitivity(stage,probe):
    data,h,metrics,state = stage
    assert not metrics["different"]
    shifts,adjusted,repeated = [],[],[]
    concentrations = []
    for i,(r,test) in enumerate(zip(data,probe,strict=True)):
        assert r["group"]==int(test["group"]) and r["shell"]==int(test["shell"])
        assert float(test["original"])==r["reported"] and r["stage_energy"]==float(test["energy"])
        # Same fixed gas and group coefficients. Propagate a change of
        # the per-gram exchange through the shell mass and quadrature.
        delta = fused_exchange(r)-(r["absorb"]-r["emit"])
        shift = h*r["mass"]*delta
        residual = h*r["reported"]
        shifts.append(abs(shift))
        adjusted.append(abs(residual+shift))
        repeated.append(abs(h*float(test["repeated"])))
        if i%NG==0:
            concentrations.append([])
        concentrations[-1].append((abs(residual),r["stage_energy"],
                                    abs(float(test["updated"])-r["stage_energy"])))
    def sums(terms):
        return tuple(math.fsum(xs) for xs in zip(*terms,strict=True))
    shell = [sums(terms) for terms in concentrations]
    peak = max(range(len(shell)),key=lambda j:shell[j][0])
    gross = metrics["reported_erg"]
    assert gross>0 and all(s[1]>0 for s in shell)
    return dict(gross_erg=gross,thermal_erg=metrics["reported_thermal_erg"],
                change_bound_erg=math.fsum(shifts),fused_estimate_erg=math.fsum(adjusted),
                reevaluated_erg=math.fsum(repeated),peak_gross_shell=peak+1,
                peak_shell_change=shell[peak][2]/shell[peak][1],
                max_shell_change=max(s[2]/s[1] for s in shell),
                **conditioning(data,state,h))


def check(trace,prefix,response,steps):
    budgets = {r["step"]:r for r in rows(prefix/"radiation_budget.csv")}
    for k in steps:
        a = budgets[k]
        names = ("tr","bdf")
        stages = [check_stage(trace/k,part,float(a["dt_s"]),1e-6) for part in names]
        assert all(v==float(a[key]) for key,v in budget(stages,"reported").items())
        for part,stage in zip(names,stages,strict=True):
            yield dict(step=k,stage=part,
                       **sensitivity(stage,rows(response/f"{k}-{part}.csv")))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<5:
        raise SystemExit("Enable assertions and specify TRACE PREFIX RESPONSE STEP [STEP ...]")
    data = list(check(*map(Path,sys.argv[1:4]),sys.argv[4:]))
    output = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    output.writeheader()
    output.writerows(data)
