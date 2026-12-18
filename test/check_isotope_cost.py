"""Compare allocations of replayed and archived isotope steps, excluding compilation."""
import csv
import sys
from pathlib import Path
from math import fsum


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def report(root, work):
    records = rows(work)
    for name, grid in (("gravity", 8), ("guard", 8), ("guardfine", 32)):
        def select(table):
            return [r for r in table if int(r["n"]) == grid]

        archive = root / name
        baseline = select(rows(archive / "cost.csv"))
        steps = select(rows(archive / "steps.csv"))
        replay = select(r for r in records if r["name"] == name)
        if not steps:
            raise ValueError(f"Missing archive for {name}")
        for i, (s, a, b) in enumerate(zip(steps, baseline, replay, strict=True), 1):
            if not int(s["i"]) == int(a["i"]) == int(b["i"]) == i:
                raise ValueError(f"Step order for {name}")
            for field in ("dt_used", "err_est", "niters", "gmres"):
                if float(s[field]) != float(b[field]):
                    raise ValueError(f"Different {field} for {name} step {i}")
            if float(a["compile_s"]) or float(b["compile_s"]):
                raise ValueError(f"Compilation included for {name} step {i}")
        result = dict(name=name, grid=grid, steps=len(steps),
                      seconds=fsum(float(r["dt_used"]) for r in steps),
                      newton=sum(int(r["niters"]) for r in steps),
                      gmres=sum(int(r["gmres"]) for r in steps))
        for label, data in (("archive", baseline), ("solver", replay)):
            result[label + "_bytes"] = sum(int(r["bytes"]) for r in data)
            result[label + "_wall_s"] = fsum(float(r["wall_s"]) for r in data)
            result[label + "_maxrss_bytes"] = max(int(r["peak_rss_bytes"]) for r in data)
        yield result


if __name__ == "__main__":
    data = list(report(*map(Path, sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
