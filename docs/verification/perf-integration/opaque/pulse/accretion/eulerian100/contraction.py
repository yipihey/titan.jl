"""Compare enclosed mass and infall independently of the surface finder."""
import csv
import math
import sys
from bisect import bisect_left
from pathlib import Path

from collapse import track
from compare import rows
from profiles import checkpoint, MSUN, RSUN


def enclosed(m, r, radius):
    """Constant density in each finite volume. Mass and radius in solar units."""
    j = bisect_left(r, radius)
    if j == len(r) or radius < 0:
        raise ValueError("radius outside grid")
    if r[j] == radius:
        return m[j]
    f = (radius**3 - r[j-1]**3) / (r[j]**3 - r[j-1]**3)
    return m[j-1] + f*(m[j]-m[j-1])


def measure(sample, nz):
    step, density, temp, _, surface, root = sample
    path, (m, r, u, rho, t) = checkpoint(root, step, nz, ("m", "r", "u", "rho", "T"))
    if not (len(m) == len(r) == len(u) == nz+1 and len(rho) == len(t) == nz
            and m[0] == r[0] == u[0] == 0 and math.isclose(rho[0], density, rel_tol=1e-6)
            and math.isclose(t[0], temp, rel_tol=1e-6)):
        raise ValueError(f"history mismatch at {path}")
    for k, d in enumerate(rho):
        dm = (4*math.pi/3)*d*(r[k+1]**3-r[k]**3)
        if dm <= 0 or not math.isclose(m[k+1]-m[k], dm, rel_tol=1e-6):
            raise ValueError(f"shell mass mismatch at {path} shell {k+1}")
    r = [x/RSUN for x in r]
    m = [x/MSUN for x in m]
    peak = min(range(nz+1), key=u.__getitem__)
    # Strongest outward drop in velocity per log radius before peak infall.
    i = max(range(1, peak), key=lambda k: (u[k]-u[k+1])/math.log(r[k+1]/r[k]))
    j = min(range(nz+1), key=lambda k: abs(m[k]-surface))
    if not math.isclose(m[j], surface, rel_tol=1e-6):
        raise ValueError(f"surface mismatch at {path}")
    apertures = [enclosed(m, r, x) for x in (.1, .5, 1, 2, 5, 10, 20)]
    return [nz, step, rho[0], t[0], m[j], r[j], r[i], r[i+1], m[i], m[i+1],
            r[peak], m[peak], u[peak]/1e5, *apertures]


def timed(samples, nz, origin=.01):
    """Seconds since first crossing of the chosen central density, using accepted durations."""
    dt = {}
    previous = None
    age = None
    for sample in samples:
        step, density, _, _, _, root = sample
        if root not in dt:
            filename = "steps_eulerian.csv" if nz == 100 else "solver.csv"
            dt[root] = {int(r["step"]): float(r["dt_s"]) for r in rows(root / filename)}
        if previous and previous[0]+1 != step:
            raise ValueError("history gap")
        if age is not None:
            age += dt[root][step]
        elif density >= origin:
            if previous is None:
                raise ValueError("missing age origin")
            age = dt[root][step]*math.log(density/origin)/math.log(density/previous[1])
        previous = sample
        if age is not None:
            yield age, sample


def pairs(coarse, parent, continuation, origin=.01):
    fine = list(timed(track(parent, 209, continuation), 209, origin))
    for age, sample in timed(track(coarse, 100, continuation), 100, origin):
        step, density = sample[:2]
        if step > 500:
            return
        if step < 250 or step % 25:
            continue
        yield step, "anchor", age, measure(sample, 100)
        for label, k in (
            ("density", next(i for i, (_, x) in enumerate(fine) if x[1] >= density)),
            ("age", next(i for i, (t, _) in enumerate(fine) if t >= age)),
        ):
            if k == 0:
                raise ValueError("missing first-crossing bracket")
            for t, side in fine[k-1:k+1]:
                yield step, label, t, measure(side, 209)


HEADER = ("anchor match age_s nz step rho_c Tc M_surface R_surface R_drop_in R_drop_out "
          "M_drop_in M_drop_out R_peak M_peak u_peak_kms "
          "M_r0.1 M_r0.5 M_r1 M_r2 M_r5 M_r10 M_r20").split()


def sensitivity(paths, writer):
    writer.writerow(["origin_cgs", "first_anchor", "field", "min_ratio", "max_ratio"])
    for origin in (.001, .005, .01, .02):
        ratios = []
        for step, label, _, data in pairs(*paths, origin=origin):
            record = dict(zip(HEADER[3:], data, strict=True))
            if label == "anchor":
                reference = record
            elif label == "age":
                ratios.append((step, {k: reference[k]/record[k] for k in
                              ("M_peak", "M_surface", "M_r1", "Tc", "u_peak_kms", "R_peak")}))
        for first in (250, 300):
            for key in ratios[0][1]:
                q = [r[key] for step, r in ratios if step >= first]
                writer.writerow([origin, first, key, min(q), max(q)])


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    paths = list(map(Path, sys.argv[1:4]))
    if sys.argv[4:] == ["--sensitivity"]:
        sensitivity(paths, writer)
    else:
        writer.writerow(HEADER)
        for anchor, label, age, data in pairs(*paths):
            writer.writerow([anchor, label, f"{age:.12g}", *(f"{v:.9g}" for v in data)])
