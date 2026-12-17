"""Reconstruct accepted H₂ energy from stage powers in verified cloud prefixes.

Use cloud_prefix.py first, including --parent for a continuation. Give the
prefix directories in chronological order. Report signed imbalance and
separate diagnostic magnitudes, all in erg. No corrections to the ledger.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_prefix import STAGES, valid_advance
from cloud_boundary_work import records


def integrate_powers(mode,dt,powers):
    """Ordered H₂ stage powers in erg/s to accepted step energy in erg."""
    if mode not in STAGES or len(powers)!=len(STAGES[mode]):
        raise ValueError("Incorrect number of H₂ stages for integration method")
    if mode=="trbdf2":
        # Same evaluation order as _with_budget in H2Coupling.jl.
        gamma = 2.-math.sqrt(2.)
        b = (1-gamma)**2/(gamma*(2-gamma))
        c2 = (1-gamma)/(2-gamma)
        a,bdf = powers
        power = gamma*(1+b)*a + c2*bdf
    else:
        power = powers[0]
    if not (0<dt<math.inf and math.isfinite(dt*power)):
        raise ValueError("Invalid line energy")
    return dt*power


def line_energy(mode,dt,stages,key):
    if [r["stage"] for r in stages]!=list(STAGES[mode]):
        raise ValueError("Incorrect stage order")
    return integrate_powers(mode,dt,[float(r[key]) for r in stages])


def budgets(prefixes, *, anchor=(0,(0.,0.))):
    """For a sliced ledger supply the checkpoint step and two-part clock before its first row."""
    step,previous = anchor
    for p in prefixes:
        stages = records(p/"h2_stages.csv")
        sources = (records(p/(key+".csv")) for key in ("solver","conservation","radiation_budget"))
        for accepted,budget,rad in zip(*sources,strict=True):
            step += 1
            dt,hi,lo = (float(accepted[k]) for k in ("dt_s","time_s","time_lo_s"))
            mode = accepted["mode"]
            part = [next(stages,None) for _ in STAGES[mode]]
            if any(r is None or int(r["step"])!=step for r in (accepted,budget,rad,*part)):
                raise ValueError(f"Missing or mismatched step {step}")
            if dt!=float(rad["dt_s"]) or not valid_advance(previous,(hi,lo),dt):
                raise ValueError(f"Invalid clock at step {step}")
            previous = hi,lo
            def check(field):
                value = line_energy(mode,dt,part,field+"_erg_s")
                if value!=float(budget["h2_"+field+"_erg"]):
                    raise ValueError(f"Inconsistent {field} energy at step {step}")
                return value
            held,escape = check("held"),check("escaped")
            imbalance = float(budget["imbalance"])
            absolute = float(rad["absolute_erg"])
            if not math.isfinite(imbalance) or not 0<=absolute<math.inf:
                raise ValueError("Invalid energy diagnostic")
            yield dict(step=step,time_s=hi,time_lo_s=lo,escaped_erg=escape,
                       held_minus_escaped_erg=held-escape,imbalance_erg=imbalance,
                       radiation_abs_erg=absolute,
                       imbalance_per_escape=imbalance/escape if escape else None)
        if next(stages,None) is not None:
            raise ValueError("Unused stage records")


def summary(rows):
    """Separate the H₂ transfer mismatch from the reported step imbalances."""
    if not rows:
        raise ValueError("No accepted steps")
    refresh=[-r["held_minus_escaped_erg"] for r in rows]
    imbalance=[r["imbalance_erg"] for r in rows]
    remainder=[a-b for a,b in zip(imbalance,refresh)]
    def gross(seq):
        return math.fsum(map(abs,seq))
    scale=gross(r["escaped_erg"] for r in rows)
    # Each numerator uses absolute values per step. Opposite signs can
    # still cancel within a step, so these three ratios need not add up.
    result=dict(steps=len(rows),time_s=rows[-1]["time_s"],time_lo_s=rows[-1]["time_lo_s"],
                abs_escape_erg=scale)
    for key,values in (("imbalance",imbalance),("refresh",refresh),("remainder",remainder)):
        result[key+"_erg"]=math.fsum(values)
        result["abs_"+key+"_per_escape"]=gross(values)/scale if scale else None
    return result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefixes",type=Path,nargs="+")
    parser.add_argument("--summary",action="store_true",help="Report interval sums and absolute errors relative to escape")
    args=parser.parse_args()
    rows = list(budgets(args.prefixes))
    if not rows:
        parser.error("No accepted steps")
    if args.summary:
        rows=[summary(rows)]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
