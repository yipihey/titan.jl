"""Compare identical-state probes. Arguments follow the order in README.md."""
import csv
import math
import sys


def snapshot(path):
    with open(path) as source:
        return {(r["name"], int(r["k"]), int(r["g"])): float(r["value"])
                for r in csv.DictReader(source)}


def compare(paths):
    names = ["archive", "upstream", "mixing", "drag", "front", "slab", "momentum"]
    if len(paths) != len(names):
        raise ValueError("Expected one checkpoint probe per case")
    cases = [snapshot(path) for path in paths]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["field", "index", "component", *names])
    for k in range(115, 121):
        for name, components in [("D_if", [1]), ("F_conv", [1]), ("chi_m", [2, 4]),
                                 ("emiss", [2, 4]), ("residual", [3, 5, 8, 9, 12, 19, 22, 43])]:
            for g in components:
                values = [case[name, k, g] for case in cases]
                if not all(map(math.isfinite, values)):
                    raise ValueError((name, k, g))
                writer.writerow([name, k, g, *values])


if __name__ == "__main__":
    compare(sys.argv[1:])
