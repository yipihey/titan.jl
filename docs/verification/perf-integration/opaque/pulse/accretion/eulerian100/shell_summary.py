"""Check shell energy diagnostics and integrate endpoint powers in erg/g."""
import csv
import math
import sys
from pathlib import Path

from compare import rows

TERMS = "gravity kin visc pressure advect conv turb conduction nuclear neutrinos h2 ir other_groups".split()


def load(path):
    data = {}
    for r in rows(path):
        key = int(r["k"]), int(r["step"])
        if key in data:
            raise ValueError(f"duplicate {key}")
        data[key] = {name: float(x) for name, x in r.items()}
        if not all(map(math.isfinite, data[key].values())):
            raise ValueError(f"invalid data at {key}")
    return data


def check_rate(row):
    total = math.fsum(row[name] for name in TERMS)
    scale = math.fsum(abs(row[name]) for name in TERMS)
    # Mass-flux cancellation loses precision against the large binding energy.
    # Require eight significant digits relative to gross power, even near balance.
    if max(abs(row["gap"]), abs(row["total"]-total)) > 1e-8 * scale:
        raise ValueError("gas residual mismatch")


def integrate(rates, changes, solver, k, start, end):
    if end <= start:
        raise ValueError("need increasing step numbers")
    a = rates[k, start]
    check_rate(a)
    initial = a
    powers = dict.fromkeys(TERMS + ["total"], 0.)
    increments = dict.fromkeys(["temperature", "other", "order_spread"], 0.)
    elapsed = 0.
    for step in range(start+1, end+1):
        b = rates[k, step]
        check_rate(b)
        c = changes[k, step]
        dt = c["dt"]
        clock = (b["time"]-a["time"]) + (b["time_lo"]-a["time_lo"])
        if dt <= 0 or dt != solver[step] or not math.isclose(dt, clock, rel_tol=1e-12):
            raise ValueError(f"clock mismatch at {step}")
        if c["de"] != b["e"]-a["e"] or c["dT"] != b["T"]-a["T"]:
            raise ValueError(f"endpoint mismatch at {step}")
        if not math.isclose(c["temperature"]+c["other"], c["de"], abs_tol=math.ulp(b["e"])):
            raise ValueError(f"EOS split mismatch at {step}")
        elapsed += dt
        for name in powers:
            powers[name] += (a[name]+b[name]) * (dt/2)
        for name in increments:
            increments[name] += c[name]
        a = b
    de = a["e"]-initial["e"]
    return dict(k=k, start=start, end=end, seconds=elapsed, T0=initial["T"], T1=a["T"],
                de=de, **increments, **powers, remainder=de-powers["total"])


if __name__ == "__main__":
    root, archive = map(Path, sys.argv[1:3])
    rates = load(root/"rates.csv")
    changes = load(root/"changes.csv")
    solver = {int(r["step"]): float(r["dt_s"]) for r in rows(archive/"solver.csv")}
    bounds = list(map(int, sys.argv[3:]))
    if len(bounds) < 2:
        raise ValueError("supply start and end steps")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    for lo, hi in zip(bounds, bounds[1:]):
        for k in range(131, 136):
            row = integrate(rates, changes, solver, k, lo, hi)
            if lo == bounds[0] and k == 131:
                writer.writerow(row)
            writer.writerow([f"{x:.10g}" for x in row.values()])
