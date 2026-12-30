"""Screen accepted isotope stages offline. Never adjust abundances or clocks."""
import csv
from itertools import product
from pathlib import Path
import sys

from compare import rows
from isotope_stages import report


def relative(row, trace):
    # Rd already includes stage duration divided by current shell mass.
    # The BDF history is extrapolated and may have either sign.
    return abs(float(row["Rd"])) / max(trace, abs(float(row["old_d"])), float(row["d"]))


def sweep(data):
    # Require complete, finite, paired stages before counting exceptions.
    list(report(data))
    for trace, tol in product((1e-9, 1e-8, 1e-7), (1e-7, 1e-6, 1e-5)):
        flagged = [r for r in data if relative(r, trace) > tol]
        steps = sorted({int(r["step"]) for r in flagged})
        other = [relative(r, trace) for r in data if int(r["step"]) not in steps]
        negative = [r for r in data if float(r["old_d"]) < 0]
        yield dict(trace=trace, tolerance=tol, samples=len(data), flagged=len(flagged),
                   steps=" ".join(map(str, steps)), tr=sum(r["stage"]=="tr" for r in flagged),
                   negative=len(negative), negative_flagged=sum(relative(r, trace)>tol for r in negative),
                   max_other_steps=max(other, default=None),
                   peak=max(relative(r, trace) for r in data))


if __name__ == "__main__":
    data = list(rows(Path(sys.argv[1])))
    results = list(sweep(data))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(results[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
