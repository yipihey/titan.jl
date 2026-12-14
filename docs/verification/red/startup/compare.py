"""Compare accepted steps on a common clock. Run from any directory with Python 3."""
import csv
import math
from fractions import Fraction
from itertools import chain
from pathlib import Path

HERE = Path(__file__).resolve().parent
YEAR = 31557600
END = 15000
FILES = {
    "Run 47": HERE / "run47.csv",
    "Run 49": HERE.parent / "density/settling/history.csv",
    "Run 54–55": HERE.parents[1] / "continuum/angular/continued/core.csv",
    "Compact": HERE / "eulerian_abn02.csv",
    "Compact 0.03": HERE / "eulerian_abn02_0p03.csv",
    "Compact clean": HERE / "eulerian_abn02_clean.csv",
}


def samples(path, *, bracket=False):
    """Optionally retain the next accepted step to bracket the cutoff."""
    previous = 0
    expected = 1
    with path.open() as f:
        for row in csv.DictReader(f):
            step = int(row["step"])
            if step == 0 and expected == 1:
                continue
            if "j_star" in row:
                if int(row["j_star"]) != 1:
                    raise ValueError("Envelope no longer includes all interior faces")
                keys = ("t_s", "T_c", "rho_c", "u_env_max_kms")
            else:
                keys = ("time_s", "centre_K", "centre_g_cm3", "max_u_km_s")
            t, temp, rho, speed = (float(row[k]) for k in keys)
            lo = float(row.get("time_lo_s",0))
            if step != expected or not all(map(math.isfinite, (t, lo, temp, rho, speed))):
                raise ValueError(f"Invalid history at {path} step {step}")
            clock = Fraction(t) + Fraction(lo)
            if clock <= previous:
                raise ValueError(f"Non-increasing clock at {path} step {step}")
            if clock > END * YEAR and not bracket:
                return
            yield step, t / YEAR, temp, rho, max(0., speed) * 1000
            if clock >= END * YEAR:
                return
            expected += 1
            previous = clock
    raise ValueError(f"Truncated history at {path}")


def summarize(name, rows):
    _, ages, temps, densities, speeds = zip(*rows)
    peak = speeds.index(max(speeds))
    return [name, len(rows), min(temps), max(temps), max(temps)-min(temps),
            min(densities), max(densities), max(speeds), ages[peak], rows[peak][0]]


def time_average(name, rows):
    """Integrate the sampled maximum outward speed on the common time window."""
    start = rows[0][1]
    if start != 2e6 / YEAR or rows[-1][1] < END:
        raise ValueError(f"History does not bracket the common interval for {name}")
    lower, linear, upper = [], [], []
    for left, right in zip(rows,rows[1:]):
        span = right[1] - left[1]
        dt = min(right[1], END) - left[1]
        if not 0 < dt <= span:
            raise ValueError(f"Invalid bracketing interval for {name}")
        a, b = left[-1], right[-1]
        lower.append(dt * min(a,b))
        linear.append(dt * (a + 0.5 * (b-a) * dt/span))
        upper.append(dt * max(a,b))
    return [name, start, END, *(math.fsum(v)/(END-start) for v in (lower,linear,upper))]


if __name__ == "__main__":
    import sys
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--average", action="store_true", help="Time-weight peak outward face speed")
    parser.add_argument("histories", type=Path, nargs="*", help="Additional red_reversal CSV files")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if args.average:
        writer.writerow(["run", "start_yr", "end_yr", "lower_m_s", "linear_m_s", "upper_m_s"])
    else:
        writer.writerow(["run", "steps", "min_K", "max_K", "range_K", "min_g_cm3", "max_g_cm3",
                         "peak_out_m_s", "peak_out_yr", "peak_out_step"])
    report = time_average if args.average else summarize
    extra = ((p.stem,p) for p in args.histories)
    for label, source in chain(FILES.items(), extra):
        writer.writerow(report(label, list(samples(source,bracket=args.average))))
