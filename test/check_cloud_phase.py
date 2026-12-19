"""Compare the projected and complex face calculations against the direct solve."""
import csv
import math
import sys
from pathlib import Path


def rows(path):
    with path.open() as stream:
        data = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    assert all(math.isfinite(x) for row in data for x in row.values())
    return data


def check(before, after):
    for name in ("history", "scan", "brackets"):
        a, b = (rows(folder/(name+".csv")) for folder in (before, after))
        assert len(a) == len(b)
        if name == "history":
            assert [r["step"] for r in a] == list(range(310, 378))
        elif name == "scan":
            assert [r["T2_K"] for r in a] == list(range(300, 427))
        else:
            assert len(a) == 80
            for i in range(0, len(a), 2):
                x, y = a[i:i+2]
                j = i//2 % 20 + 1
                assert x["iteration"] == y["iteration"] == j
                assert y["T2_K"] - x["T2_K"] == 2.**-j
                assert x["mean_real"]*y["mean_real"] < 0
                assert x["mean_imag"]*y["mean_imag"] > 0
        for x, y in zip(a, b):
            assert x.keys() == y.keys()
            assert all(x[k] == y[k] for k in x.keys() - {"flux"})
        print(name, len(a))
        for k in ("gamma_error", "nad_error", "backward"):
            print(k, max(r[k] for r in a))
        for records, expected in ((a, "reconstructed"), (b, "pressure_flux")):
            # Use absolute discrepancies. Some fluxes are tiny differences
            # between buoyant driving and radiative cooling of the parcel.
            error = max(abs(r["flux"]-r[expected]) for r in records)
            # Normalize by the largest flux in this series to avoid dividing
            # by a nearly cancelling local value. Allow rounding in the two
            # pressure conversions and the measured response discrepancy.
            scale = max(abs(r[expected]) for r in records)
            assert error <= scale*(64*sys.float_info.epsilon +
                                   2*max(r["gamma_error"] for r in records))
            print(expected, "max absolute flux difference", error)
        if name == "brackets":
            for i in (38, 78):
                for x, y in zip(a[i:i+2], b[i:i+2]):
                    print("edge", x["T2_K"], x["mean_real"], x["mean_imag"],
                          x["flux"], y["flux"])


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
