"""Attribute the residual after each attempted thermal correction at fixed fields."""
import csv
from itertools import groupby
from pathlib import Path
import sys

from check_thermal_retry import audit, read, require


def omit_group(shells):
    # The combined temperature row contains the sum of all the radiation
    # rows. Remove one contribution to the reconstructed gas defect.
    # Never modify a separate gas equation. No stage is accepted this way.
    peaks = [0.]*6
    for s in shells:
        scale = float(s["dt"])/float(s["acoustic"])/float(s["tol"])
        for j in range(6):
            term = float(s[f"row{j+1}"]) if s["combined"]=="true" else 0.
            peaks[j] = max(peaks[j], abs(float(s["gas"])+term)*scale)
    return {f"without_{g+1}":v for g,v in enumerate(peaks)}


def check(root, trace):
    gates = (r for r in read(trace/"gates.csv") if r["phase"]=="after")
    for row, (number, shells) in zip(audit(root,trace), groupby(gates,lambda r:r["call"]),strict=True):
        require(number==row["call"],"Wrong trial")
        yield dict(**row, **omit_group(shells))


if __name__=="__main__":
    results = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
