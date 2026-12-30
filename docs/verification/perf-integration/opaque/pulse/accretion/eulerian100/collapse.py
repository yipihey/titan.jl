"""First upward density crossings in the collapse, including early accretion."""
import csv
import hashlib
import math
import subprocess
import sys
from pathlib import Path

from compare import rows

MH = 1.6735575e-24


def central(path, step):
    filename = path / "ck" / f"ck_{step:09d}.h5"
    raw = subprocess.check_output([
        "h5dump", "-y", "-m", "%.17g",
        "-d", "/state/rho", "-s", "0", "-c", "1",
        "-d", "/state/T", "-s", "0", "-c", "1",
        "-d", "/state/x_chem", "-s", "0,1", "-c", "1,1", filename
    ], text=True)
    return [float(s.split("}")[0]) for s in raw.split("DATA {")[1:]]


def track(root, nz, continuation):
    if nz != 209:
        for r in rows(root / "steps_eulerian.csv"):
            yield (int(r["step"]), float(r["rho_c"]), float(r["T_c"]),
                   float(r["xH2_c"]), float(r["M_star_Msun"]), root)
        return

    ck = "ck/ck_000000681.h5"
    original = hashlib.sha256((root / ck).read_bytes()).digest()
    if original != hashlib.sha256((continuation / "parent" / ck).read_bytes()).digest():
        raise ValueError("Run 110 parent mismatch")
    for path in (root, continuation):
        for r in rows(path / "diagnostics.csv"):
            step = int(float(r["step"]))
            if path == root and step > 681:
                break
            if path == continuation and step <= 681:
                continue
            yield (step, 10**float(r["logn_c"])*MH, float(r["T_c"]),
                   None, float(r["M_surface"]), path)


def crossings(root, nz, continuation):
    stream = track(root, nz, continuation)
    right = next(stream)
    targets = [10.**i for i in range(-17, -1)] + [.02, .05, .09, .1, .15]
    if right[1] >= targets[0]:
        raise ValueError("initial density too high")
    for target in targets:
        while right[1] < target:
            left, right = right, next(stream)
            if left[0]+1 != right[0]:
                raise ValueError("history gap")
        samples = []
        for step, rho, temp, h2, mass, path in (left, right):
            if nz == 209:
                rc, tc, h2 = central(path, step)
                if not (math.isclose(rc, rho) and math.isclose(tc, temp)):
                    raise ValueError(f"history mismatch at {step}")
            samples.append((rho, temp, h2, mass))
        a, b = samples
        weight = math.log(target/a[0])/math.log(b[0]/a[0])
        estimate = [(1-weight)*x + weight*y for x,y in zip(a[1:], b[1:])]
        yield [target, nz, left[0], right[0], *a, *b, *estimate]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("rho_cgs nz left right rho0 T0_K xH2_0 M0_Msun rho1 T1_K xH2_1 M1_Msun T_K xH2 M_Msun".split())
    coarse, parent, older, run110 = map(Path, sys.argv[1:])
    for group in zip(crossings(coarse, 100, run110), crossings(parent, 209, run110),
                     crossings(older, 300, run110), strict=True):
        for sample in group:
            writer.writerow([f"{x:.8g}" for x in sample])
