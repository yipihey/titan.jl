"""Isolate loss from rounding individual TR-BDF2 values at fixed stage rates.

Only unchanged IR endpoints with zero storage at both stages are used.
Inputs are the recorded Float64 values. Fraction keeps subsequent
operations exact except when explicitly rounding a density to Float64.
"""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys

from cloud_ledger_balance import rows


def rounding(folder):
    gamma = 2.0 - math.sqrt(2.0)
    B = (1.0-gamma)**2 / (gamma*(2.0-gamma))
    for cell in rows(folder / "cells.csv"):
        if cell["g"] != 1 or cell["change"] != 0:
            continue
        if cell["tr_storage"] or cell["bdf_storage"]:
            raise ValueError("Need zero storage in both stage rows")
        E, V, tr, bdf = (Fraction(cell[key]) for key in ("E", "V", "tr", "bdf"))
        width = Fraction(math.ulp(cell["E"]))
        # Rates frozen to the accepted state. The TR term includes
        # the physical quadrature weight 1+B. BDF has unit weight.
        a = -tr / V
        dtr = a / Fraction(1.0+B)
        dbdf = -bdf / V
        stage = Fraction(float(E+dtr))
        end = Fraction(float(stage + Fraction(B)*(stage-E) + dbdf))
        once = Fraction(float(E+a+dbdf))
        yield dict(step=int(cell["step"]), shell=int(cell["k"]),
                   required=float((a+dbdf)/width), tr_increment=float(dtr/width),
                   bdf_increment=float(dbdf/width), rounded_tr=float((stage-E)/width),
                   rounded_stages=float((end-E)/width), rounded_once=float((once-E)/width))


if __name__ == "__main__":
    results = list(rounding(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
