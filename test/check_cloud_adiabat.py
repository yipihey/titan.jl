"""Compare the old and trial parcel response with a complex first-law calculation.

python3 -B test/check_cloud_adiabat.py ORIGINAL/adiabat.csv TRIAL/adiabat.csv
"""
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with Path(path).open() as stream:
        for row in csv.DictReader(stream):
            values = {k:float(v) for k,v in row.items()}
            if not all(map(math.isfinite, values.values())):
                raise ValueError("Nonfinite response")
            yield values


def compare(original, trial):
    fields = {"gamma":"adiabatic_gamma", "nad":"adiabatic_nad", "cp":"adiabatic_cp",
              "gas_gamma":"gas_adiabatic_gamma", "gas_cp":"gas_adiabatic_cp"}
    errors = {field: [] for field in fields}
    keys, changes = set(), []
    largest_flux_gap = 0.
    for a,b in zip(rows(original),rows(trial),strict=True):
        key = a["step"], a["zone"]
        if key in keys:
            raise ValueError(f"Repeated checkpoint and zone {key}")
        keys.add(key)
        # With the same reaction, opacity and EOS inputs the reference
        # derivatives, turnover frequency and pressure gradient must coincide.
        for k in ("step","zone","omega","adiabatic_sup",*fields.values()):
            if a[k] != b[k]:
                raise ValueError(f"Changed reference {k} at {key}")
        for field,ref in fields.items():
            # The complex solve can have a small real projection. Include
            # the full discrepancy instead of dropping small denominators.
            if a[ref] == 0:
                raise ValueError(f"Relative error undefined for {field} at {key}")
            errors[field].append((abs(a[field]/a[ref]-1),abs(b[field]/a[ref]-1)))
        # Only gamma was substituted in the old-state prediction. The
        # updated cP also has a small change from floating-point rounding.
        if (a["adiabatic_flux"] > 0) != (b["flux"] > 0):
            raise ValueError(f"Predicted flux direction differs at {key}")
        largest_flux_gap = max(largest_flux_gap, abs(a["adiabatic_flux"]-b["flux"]))
        if a["flux"] * b["flux"] < 0:
            changes.append(key)
    if not keys:
        raise ValueError("Empty replay")
    print(len(keys),"samples,",len(changes),"sign changes")
    print(f"largest absolute flux prediction gap {largest_flux_gap:.6g} erg cm^-2 s^-1")
    for field,data in errors.items():
        old,new = map(max, zip(*data))
        print(field,f"max relative discrepancy {old:.6g} -> {new:.6g}")
        # Allow 64 Float64 ulps at unity for the composed products,
        # divisions and projection in this fixed sample.
        if new > 64*math.ulp(1.0):
            raise ValueError(f"Trial disagrees for {field}")


if __name__ == "__main__":
    compare(*sys.argv[1:])
