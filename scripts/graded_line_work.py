"""Compare accepted-stage work with all attempts in archived TR-BDF2 runs."""
import csv
from math import fsum
from pathlib import Path
import sys
import tomllib


def records(path, stop):
    with path.open() as f:
        for row in csv.DictReader(f):
            yield row
            if int(row["step"])==stop and row.get("stage","endpoint")=="endpoint":
                return
    raise ValueError(f"{path} is incomplete")


def window(folder, first, last):
    solver = tomllib.loads((folder/"config.toml").read_text())["solver"]
    if solver["h2_iteration"]!="secant":
        raise ValueError("Requires an unpredicted initial field in both stages")
    tol = solver["h2_coupling_tol"]
    def rows(name):
        return [r for r in records(folder/name,last) if int(r["step"])>=first]
    work,stages = rows("solver.csv"),rows("h2_stages.csv")
    steps = list(range(first,last+1))
    if not steps or [int(r["step"]) for r in work]!=steps or any(r["mode"]!="trbdf2" for r in work):
        raise ValueError("Expected consecutive TR-BDF2 steps")
    if [(int(r["step"]),r["stage"]) for r in stages]!=[(i,p) for i in steps for p in ("midpoint","endpoint")]:
        raise ValueError("Incomplete or misordered H₂ stages")
    def total(group,key):
        return sum(int(r[key]) for r in group)
    retries = total(work,"rejected_newton")+total(work,"rejected_error")
    held_repeats = 0
    classified = thermal_failed = relative_only = 0
    for r,m,e in zip(work,stages[::2],stages[1::2],strict=True):
        if not int(r["rejected_newton"]) and not int(r["rejected_error"]):
            if any(int(r[k])!=total([m,e],k) for k in ("newton","gmres")):
                raise ValueError("Stage work differs from solver history")
            # Both baseline runs use secant. Each stage starts with a
            # transfer request. A failed held gas row can repeat the gas
            # solve before making the next transfer request.
            delta = 2+total([m,e],"solves")-int(r["h2_transfers"])-int(r["h2_reuses"])
            if delta<0:
                raise ValueError("Unexpected extra transfers")
            held_repeats += delta
            # Without a held-field retry, every gas solve produced a
            # refresh. Secant always accepts a closed first refresh.
            if delta==0:
                for b in (m,e):
                    classified += 1
                    thermal = float(b["first_thermal"])>tol
                    repeated = int(b["solves"])>1
                    if thermal and not repeated:
                        raise ValueError("Accepted an open thermal balance")
                    if "first_relative" in b and repeated!=(thermal or float(b["first_relative"])>tol):
                        raise ValueError("Inconsistent first refresh")
                    thermal_failed += thermal
                    relative_only += repeated and not thermal
    return dict(run=folder.name,first=first,last=last,dt_s=fsum(float(r["dt_s"]) for r in work),
                retries=retries,transfers=total(work,"h2_transfers"),reuse=total(work,"h2_reuses"),
                newton=total(work,"newton"),gmres=total(work,"gmres"),
                gas_solves=total(stages,"solves"),predictions=total(stages,"predictions"),
                held_repeats_no_retry=held_repeats,
                classified_stages=classified,thermal_failed=thermal_failed,relative_only=relative_only,
                initial_thermal_max=max(float(r["first_thermal"]) for r in stages),
                final_thermal_max=max(float(r["thermal"]) for r in stages),
                final_relative_max=max(float(r["relative"]) for r in stages))


if __name__=="__main__":
    f,j = map(Path,sys.argv[1:])
    results = [window(run,first,last) for run in (f,j) for first,last in
               ((1,200),(201,270),(271,310))]
    results.extend(window(f,a,b) for a,b in ((311,415),(416,559),(560,820),(821,939),(940,1037)))
    writer = csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
