"""Verify the coverage and units of Run 56 accepted Newton updates."""
from collections import Counter
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_ledger_balance import rows


def check(folder):
    with (folder.parent / "solver.csv").open() as stream:
        counts = {int(r["step"]): int(r["newton"]) for r in csv.DictReader(stream)}
    with (folder.parent / "h2_stages.csv").open() as stream:
        solves = {(int(r["step"]), r["stage"]): int(r["solves"]) for r in csv.DictReader(stream)}
    cells = {(r["step"], r["k"]): r for r in rows(folder / "cells.csv") if r["g"] == 1}
    with (folder / "updates.csv").open() as stream:
        updates = list(csv.DictReader(stream))
    expected = {(step,shell): counts[step] for step in (240,244) for shell in (95,96)}
    if Counter((int(x["step"]), int(x["shell"])) for x in updates) != expected:
        raise ValueError("Need each accepted iteration of both shells")
    for (step, shell), count in expected.items():
        subset = [r for r in updates if int(r["step"]) == step and int(r["shell"]) == shell]
        calls = Counter()
        last = 0
        for row in subset:
            theta, it = float(row["theta"]), int(row["it"])
            if theta not in (0.5, 1.0):
                raise ValueError("Unknown integration stage")
            if it == 1:
                calls["midpoint" if theta == 0.5 else "endpoint"] += 1
            elif it != last+1:
                raise ValueError("Missing iteration")
            last = it
            E = float(row["E"])
            d = float(row["mapped"]) * math.ulp(E) / E
            u = abs(d)
            m = 1 + u + 0.5*(u/(1+u))**2
            updated = E*(m if d >= 0 else 1/m)
            if row["mask"] != "false" or (updated-E)/math.ulp(E) != float(row["actual"]):
                raise ValueError("Mapped step did not reproduce the energy update")
        if calls != {stage: solves[step,stage] for stage in ("midpoint", "endpoint")}:
            raise ValueError("Missing line iteration")
        if updated != cells[step,shell]["E"]:
            raise ValueError("Trace differs from archived endpoint")
        print(step, shell, count, "updates verified")
        if (step, shell) in ((240,96), (244,95)):
            E = cells[step,shell]["E"]
            V = cells[step,shell]["V"]
            ulp = math.ulp(E)
            print("  relative map threshold", 0.5*E*math.ulp(1.)/ulp)
            print("  product change", ((E+ulp)*V-E*V)/(ulp*V))
            for theta in (0.5, 1.):
                stage = [x for x in subset if float(x["theta"]) == theta]
                print("  theta", theta, "first raw", stage[0]["raw"],
                      "changes", [int(float(x["actual"])) for x in stage])


if __name__ == "__main__":
    check(Path(sys.argv[1]))
