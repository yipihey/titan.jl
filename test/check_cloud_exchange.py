"""Verify the cloud_exchange.jl decomposition against an independent shell replay."""
import csv
import math
from pathlib import Path
import sys
import tomllib


def rows(file):
    with file.open() as stream:
        for r in csv.DictReader(stream):
            yield {k: float(v) for k, v in r.items()}


def check(run, out, *shells):
    ng = tomllib.loads((run/"config.toml").read_text())["radiation"]["ngroups"]
    history = iter(rows(out/"groups.csv"))
    expected = {}
    for path in shells:
        for item in rows(path/"energy.csv"):
            key = item["step"], item["zone"]
            if key in expected:
                raise ValueError("Overlapping reference ranges")
            expected[key] = item
    count = 0
    seen = set()
    for item in rows(out/"energy.csv"):
        key = item["step"], item["zone"]
        if expected.pop(key) != item:
            raise ValueError(f"Different shell replay at {key}")
        seen.add(item["zone"])
        terms = []
        for g in range(1, ng+1):
            r = next(history)
            if (r["group"] != g or r["T"] != item["T_K"] or
                    not all(map(math.isfinite,r.values())) or
                    any(r[k] != item[k] for k in ("step", "zone", "time_s", "rho")) or
                    2.99792458e10*r["kap_E"]*r["E"] != r["absorption"]):
                raise ValueError(f"Incorrect group {g} at {key}")
            if g > 1:
                atoms = [r[k] for k in ("H","He","Heplus")]
                # Three individual divisions vs two additions and one division.
                if abs(math.fsum(atoms)-r["lines"]) > 6*math.ulp(math.fsum(map(abs,atoms))):
                    raise ValueError(f"Atomic line mismatch in group {g} at {key}")
            terms.extend(r[k] for k in ("absorption", "emission", "lines"))
        # Comparing a compensated sum to sequential triples and a group
        # reduction. Bound roundoff by one gross ulp per addition.
        if abs(math.fsum(terms)-item["exchange"]) > len(terms)*math.ulp(math.fsum(map(abs,terms))):
            raise ValueError(f"Inconsistent energy exchange at {key}")
        count += 1
    if len(seen)!=2 or next(history,None) is not None or any(k in seen for _, k in expected):
        raise ValueError("Incomplete or surplus records")
    print(count, "shell samples checked in", ng, "groups")


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
