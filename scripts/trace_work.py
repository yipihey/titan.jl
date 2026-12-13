"""Account for Newton and Krylov work in exact coupled TR-BDF2 replays.

python3 -B scripts/trace_work.py RUN TRACE > work.csv
Use the observer from bd1c006. The solver history counts Newton iterations
on the accepted proposal, but Krylov iterations on every attempt.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import math
from pathlib import Path
import sys

GAMMA = 2 - math.sqrt(2)
C2 = (1 - GAMMA) / (2 - GAMMA)


def records(path):
    with path.open() as f:
        yield from csv.DictReader(line for line in f if line.endswith("\n"))


def verify(run, summary, saved):
    step = int(summary["step"])
    if not (step > 0 and summary["same"] == "true" and
            summary["mode"] == saved["mode"] == "trbdf2"):
        raise ValueError("Expected exact TR-BDF2 replay")
    for key, k in (("before", step-1), ("after", step)):
        with (run / "ck" / f"ck_{k:09d}.h5").open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != summary[key]:
                raise ValueError(f"Checkpoint changed at step {k}")
    if (float(summary["dt_used"]) != float(saved["dt_s"]) or
            int(summary["gmres"]) != int(saved["gmres"]) or
            int(summary["niters"]) != int(saved["newton"])):
        raise ValueError(f"Replay work or time differs at step {step}")


def solve_work(start, rows, dt):
    theta = float(start["θ"])
    factor = {0.5: GAMMA, 1.: C2}[theta]
    at_duration = float(start["dt"]) == factor*dt
    work = Counter()
    prev = None
    leading = Counter()
    iterations = rows["iteration"]
    if not iterations:
        raise ValueError("Missing iteration history")
    residuals = {}
    for r in rows["residual"]:
        rid = r["residual"]
        if rid in residuals:
            raise ValueError("Ambiguous residual")
        residuals[rid] = r
    products = defaultdict(list)
    seen = set()
    for lin in rows["linear"]:
        iters = int(lin["iters"])
        rid = lin["residual"]
        if iters <= 0 or lin["product"] in seen or rid not in residuals:
            raise ValueError("Invalid linear solve")
        seen.add(lin["product"])
        it = int(residuals[rid]["it"])
        products[it].append(lin)
        if lin["met"] not in ("true", "false"):
            raise ValueError("Missing stopping flag")
        if lin["met"] == "false":
            work["missed_rtol"] += iters
        if (float(lin["relres"]) <= float(lin["rtol"])) != (lin["met"] == "true"):
            raise ValueError("Inconsistent linear stopping flag")
    if not set(products).issubset(range(1,len(iterations)+1)):
        raise ValueError("Unaccounted linear work")
    for it, row in enumerate(iterations,1):
        r = residuals[row["residual"]]
        if not int(r["it"]) == int(row["it"]) == it:
            raise ValueError("Mismatched Newton iteration")
        gm = int(row["gmres"])
        if sum(int(l["iters"]) for l in products[it]) != gm:
            raise ValueError("Incomplete linear trace")
        work["gmres"] += gm
        # There can be another solve for a changed active set, or an
        # unsuccessful reuse attempt before a new matrix is assembled.
        work["extra"] += sum(int(l["iters"]) for l in products[it][1:])
        peak = tuple(r[k] for k in ("idx","raw","weight","scale"))
        # Use the last assembled residual in the iteration. A second
        # linear direction can target a different active set.
        leading[r["eq"]] += gm
        if row["did_cauchy"] == "true":
            work["cauchy"] += gm
            if peak == prev:
                work["repeat"] += gm
            prev = peak
        else:
            prev = None
            if row["accepted"] == "true" and float(row["α_acc"]) < 1:
                work["damped"] += gm
        last = r
    (eq, cost), = leading.most_common(1)
    return dict(step=int(start["step"]), solve=int(start["solve"]),
                stage="TR" if theta == .5 else "BDF2", stage_s=float(start["dt"]),
                at_accepted_dt=int(at_duration), iterations=len(iterations),
                gmres=work["gmres"], extra_gmres=work["extra"],
                cauchy_gmres=work["cauchy"], repeat_gmres=work["repeat"],
                damped_gmres=work["damped"], missed_rtol_gmres=work["missed_rtol"],
                frequent_peak_eq=eq, frequent_peak_gmres=cost,
                last_peak_eq=last["eq"], last_peak_block=int(last["block"]),
                last_scaled_peak=float(last["trueres"]))


def audit(run, trace):
    steps = {}
    for row in records(trace/"summary.csv"):
        key = int(row["step"])
        if key in steps:
            raise ValueError("Duplicate summary")
        steps[key] = row
    saved = {}
    for row in records(run/"solver.csv"):
        step = int(row["step"])
        if step in steps:
            if step in saved:
                raise ValueError("Duplicate solver step")
            saved[step] = row
    grouped = defaultdict(lambda:defaultdict(list))
    for name in ("start","residual","iteration","linear"):
        for row in records(trace/(name+".csv")):
            grouped[int(row["step"]),int(row["solve"])][name].append(row)
    if not steps or steps.keys() != saved.keys() or {k[0] for k in grouped} != steps.keys():
        raise ValueError("Incomplete trace or history")
    out = []
    for step, summary in steps.items():
        verify(run,summary,saved[step])
        results = []
        for i, key in enumerate(sorted(k for k in grouped if k[0]==step),1):
            group = grouped[key]
            if i != key[1] or len(group["start"]) != 1:
                raise ValueError("Invalid solve sequence")
            results.append(solve_work(group["start"][0],group,float(summary["dt_used"])))
        if not results or results[-1]["stage"] != "BDF2" or not results[-1]["at_accepted_dt"]:
            raise ValueError(f"Missing endpoint solve at step {step}")
        if (sum(r["gmres"] for r in results) != int(summary["gmres"]) or
            sum(r["iterations"] for r in results if r["at_accepted_dt"]) != int(summary["niters"])):
            raise ValueError(f"Work totals differ at step {step}")
        out.extend(results)
    return out


if __name__ == "__main__":
    run, trace = map(Path,sys.argv[1:])
    data = audit(run,trace)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
