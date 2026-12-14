"""Audit the energy-row scale after the candidate surface forms in Run 60."""
import csv
import math
from pathlib import Path
import sys

from check_radiation_trace import NG, budget, check_stage, fixed_group, fixed_slope, rows


def summarize(step,part,stage,midpoint):
    data,h,_,state = stage
    peaks = []
    for i in range(0,len(data),NG):
        cell = data[i:i+NG]
        acoustic = cell[0]["mass"]*cell[0]["cs"]**2
        assert 0 < acoustic < math.inf
        gross = math.fsum(h*abs(r["reported"]) for r in cell)
        power,largest,group = 0.,0.,0
        for r in cell[1:]:
            term = fixed_group(r,state,1.)["residual_at_zero_erg"]
            power += max(0.,term)
            if term > largest:
                largest,group = term,int(r["group"])
        peaks.append(dict(shell=i//NG+1,group=group,acoustic=acoustic,erg=h*power,
                          fraction=h*power/acoustic,gross=gross/acoustic))
    peak = max(peaks,key=lambda r:r["fraction"])
    if part=="tr":
        assert midpoint["retry"]=="false" and float(midpoint["tr_dt"])==data[0]["dt"]
        assert all(float(midpoint[k])==peak[k] for k in ("shell","group","erg","acoustic","fraction"))
    peak_gross = max(peaks,key=lambda r:r["gross"])
    for g in range(NG):
        group_rows = data[g::NG]
        r = max(group_rows,key=lambda x:abs(x["reported"]))
        def magnitude(subset):
            return math.fsum(h*abs(x["reported"]) for x in subset)
        # Local linear test with transport, work and opacities fixed.
        # Group 1 uses a separate compensated representation.
        extra = {}
        if g:
            cells = [(x,fixed_group(x,state,h)) for x in group_rows]
            # Evaluate a rounded local correction in the linear model
            # only. Keep the original row if the proposed root is
            # negative or the shell uses a separate gas energy equation.
            def remainder(x,f):
                if not x["thermal"] or f["frozen_root"]<0:
                    return h*abs(x["reported"])
                displacement = f["frozen_root"] - x["stage_energy"]
                return h*abs(x["reported"]+fixed_slope(x,state)*displacement)
            extra = dict(
                frozen_negative_erg=magnitude(x for x,f in cells if f["frozen_root"]<0),
                frozen_unchanged_erg=magnitude(x for x,f in cells if f["frozen_root"]==x["stage_energy"]),
                frozen_remainder_erg=math.fsum(remainder(x,f) for x,f in cells),
                peak_delta=fixed_group(r,state,h)["frozen_delta"],
                peak_ulp=math.ulp(r["stage_energy"]))
        yield dict(step=step,stage=part,group=g+1,
                   gross_erg=magnitude(group_rows),
                   signed_erg=math.fsum(h*x["reported"] for x in group_rows),
                   thermal_erg=magnitude(x for x in group_rows if x["thermal"]),
                   masked_erg=magnitude(x for x in group_rows if x["mask"]),
                   changed=sum(x["newton"]!=x["reported"] for x in group_rows),
                   peak_shell=int(r["shell"]),peak_erg=h*r["reported"],
                   peak_E=r["stage_energy"],peak_merit=r["merit"],
                   stage_shell=peak_gross["shell"],stage_gross_fraction=peak_gross["gross"],
                   stage_constraint=peak["fraction"],**extra)


def response(path,stage):
    data,h,_,state = stage
    result = []
    for i,(item,r) in enumerate(zip(rows(path),data,strict=True)):
        assert int(item["shell"])==r["shell"] and int(item["group"])==r["group"]
        assert float(item["original"])==r["reported"]
        assert float(item["energy"])==r["stage_energy"]
        assert item["thermal"]==str(r["thermal"]).lower()
        expected = r["stage_energy"]
        if r["group"]>1 and r["thermal"]:
            root = fixed_group(r,state,h)["frozen_root"]
            if root>=0:
                expected = root
        assert float(item["updated"]) == expected
        result.append(dict(changed=expected!=r["stage_energy"],power=float(item["repeated"]),
                           material=float(item["material_delta"])))
        if i%NG:
            assert result[-1]["material"]==result[-2]["material"]
    for g in range(NG):
        cells = result[g::NG]
        yield dict(perturbed=sum(r["changed"] for r in cells),
                   repeated_gross_erg=math.fsum(h*abs(r["power"]) for r in cells),
                   material_change_erg=math.fsum(h*abs(r["material"]) for r in cells) if not g else "")


def audit(trace,prefix,trial,steps):
    budgets = {r["step"]:r for r in rows(prefix/"radiation_budget.csv")}
    midpoint = {r["step"]:r for r in rows(prefix/"radiation_midpoints.csv")}
    for step in steps:
        path = trace/step
        original = budgets[step]
        dt = float(original["dt_s"])
        parts = ("tr","bdf")
        stages = [check_stage(path,part,dt,1e-6) for part in parts]
        assert all(v==float(original[k]) for k,v in budget(stages,"reported").items())
        for part,stage in zip(parts,stages,strict=True):
            groups = summarize(step,part,stage,midpoint[step])
            changes = response(trial/f"{step}-{part}.csv",stage)
            for record,change in zip(groups,changes,strict=True):
                yield record | change


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    samples = list(audit(*map(Path,sys.argv[1:4]),sys.argv[4:]))
    writer = csv.DictWriter(sys.stdout,fieldnames=samples[-1],lineterminator="\n")
    writer.writeheader()
    writer.writerows(samples)
