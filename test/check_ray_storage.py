"""Validate Run 56 angular energy differences and report both time windows."""
import csv
from math import fsum
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_ledger_balance import consistent, rows


def summarize(folder):
    rays = list(rows(folder / "ray-storage.csv"))
    if [r["step"] for r in rays] != list(range(229, 366)):
        raise ValueError("Need every interval from 229 through 365")
    samples = list(rows(folder / "balance.csv"))
    if [r["step"] for r in samples] != [229, 240, 244, 251]:
        raise ValueError("Missing stage comparisons")
    for row in samples:
        r = rays[int(row["step"]) - 229]
        consistent(r["delta"], row["angular_delta"], r["gross"], 100)

    # Check an independent endpoint difference against accumulated steps.
    # Each involves a sum over 100 shells. Scale by unsigned changes
    # because differencing two representations can lose precision.
    for i, r in enumerate(rays, 1):
        if not abs(r["peak_delta"]) <= r["gross"] or r["peak"] not in range(1, 101):
            raise ValueError("Invalid shell record")
        scale = max(r["cumulative_gross"], fsum(x["gross"] for x in rays[:i]))
        consistent(fsum(x["delta"] for x in rays[:i]), r["cumulative"], scale, 100 * (i + 1))

    for path, first, last in [(folder.parent, 229, 255), (folder.parent / "stop", 256, 365)]:
        def subset(name):
            data = [r for r in rows(path / name) if first <= r["step"] <= last]
            if [r["step"] for r in data] != list(range(first, last + 1)):
                raise ValueError(f"Incomplete {name}")
            return data
        group = rays[first - 229:last - 228]
        budget = subset("conservation.csv")
        rad = subset("radiation_budget.csv")
        if any(x["dt"] != y["dt_s"] for x, y in zip(group, rad, strict=True)):
            raise ValueError("Mismatched clock")
        old = [x["imbalance"] for x in budget]
        new = [x + y["delta"] for x, y in zip(old, group, strict=True)]
        yield dict(first=first, last=last, dt=fsum(x["dt"] for x in group),
                   flux_work=fsum(x["flux_work"] for x in budget),
                   radiation=fsum(x["signed_erg"] for x in rad),
                   delta=fsum(x["delta"] for x in group),
                   frozen=fsum(x["frozen"] for x in group),
                   original=fsum(old), with_angular=fsum(new),
                   absolute=fsum(map(abs, old)), absolute_with_angular=fsum(map(abs, new)),
                   improved=sum(abs(y) < abs(x) for x, y in zip(old, new)))


if __name__ == "__main__":
    results = list(summarize(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout, fieldnames=results[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
