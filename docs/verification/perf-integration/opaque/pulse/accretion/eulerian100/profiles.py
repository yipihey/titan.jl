"""Compare finite-volume mass shells using saved checkpoints and h5dump."""
import csv
import hashlib
import math
import re
import subprocess
import sys
from pathlib import Path

from compare import history

MSUN, RSUN = 1.98847e33, 6.957e10


def checkpoint(root, step, nz, fields):
    # Checkpoint names follow the driver, independently of mesh size.
    paths = {root / "ck" / f"ck_{step:0{digits}d}.h5" for digits in (7,9)}
    matches = [p for p in paths if p.is_file()]
    if len(matches) != 1:
        raise ValueError(f"expected one checkpoint at {root} step {step}")
    path = matches[0]
    args = ["h5dump", "-y", "-m", "%.17g"]
    for key in fields:
        args.extend(["-d", "/state/" + key])
    raw = subprocess.check_output([*args, path], text=True)
    arrays = [
        list(map(float, block.replace(",", " ").split()))
        for block in re.findall(r"DATA \{([^}]+)\}", raw)
    ]
    return path, arrays


def profile(root, row, nz):
    path, (m, r, temp, rho) = checkpoint(root, row["step"], nz, ("m", "r", "T", "rho"))
    if not (len(m) == len(r) == nz+1 and len(temp) == len(rho) == nz
            and m[0] == r[0] == 0 and math.isclose(temp[0], row["temp"], rel_tol=1e-6)):
        raise ValueError(f"checkpoint or history mismatch at {path}")
    surface = min(range(nz+1), key=lambda i: abs(m[i]/MSUN-row["mass"]))
    if not math.isclose(m[surface]/MSUN, row["mass"], rel_tol=1e-6):
        raise ValueError(f"surface mismatch at {path}")
    for i in range(surface):
        dm = (4*math.pi/3)*(r[i+1]**3-r[i]**3)*rho[i]
        if dm <= 0 or not math.isclose(m[i+1]-m[i], dm, rel_tol=1e-6):
            raise ValueError(f"inconsistent shell mass at {path} zone {i+1}")
    return m, r, temp, rho, surface, hashlib.sha256(path.read_bytes()).hexdigest()


def shell(m, temp, lo, hi):
    weights = [max(0., min(b, hi)-max(a, lo)) for a, b in zip(m, m[1:])]
    if not math.isclose(sum(weights), hi-lo):
        raise ValueError("incomplete shell")
    mean = sum(w*t for w, t in zip(weights, temp, strict=True))/(hi-lo)
    return mean, sum(w > 0 for w in weights)


def main(roots):
    limits = {100: 500, 209: 6710, 300: 990}
    tracks = {nz: history(root, limits[nz]) for nz, root in roots.items()}
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("anchor_step nz step mass_Msun R_Rsun rho_c_cgs Tc_K T0_1pct_K T1_10pct_K T10_50pct_K T50_100pct_K zones0_1pct zones1_10pct zones10_50pct zones50_100pct checkpoint_sha256".split())
    for step in range(250, 501, 25):
        anchor = next(x for x in tracks[100] if x["step"] == step)
        for nz, root in roots.items():
            stride = {100: 25, 300: 10, 209: 1}[nz]
            row = min((x for x in tracks[nz] if x["step"] % stride == 0),
                      key=lambda x: abs(x["mass"]-anchor["mass"]))
            m, r, temp, rho, j, digest = profile(root, row, nz)
            bounds = [f*m[j] for f in (0, .01, .1, .5, 1)]
            means, counts = zip(*(shell(m, temp, a, b) for a, b in zip(bounds, bounds[1:])))
            data = [m[j]/MSUN, r[j]/RSUN, rho[0], temp[0], *means, *counts]
            writer.writerow([step, nz, row["step"], *(f"{x:.8g}" for x in data), digest])


if __name__ == "__main__":
    main(dict(zip((100, 209, 300), map(Path, sys.argv[1:]), strict=True)))
