"""Compare accepted steps on a common clock. Run from any directory with Python 3."""
import csv
import math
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


def samples(path):
    """Require the step after the cutoff so an incomplete run cannot look quiet."""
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
            if step != expected or not previous < t or not all(map(math.isfinite, (t, temp, rho, speed))):
                raise ValueError(f"Invalid history at {path} step {step}")
            if t > END * YEAR:
                return
            yield step, t / YEAR, temp, rho, max(0., speed) * 1000
            expected += 1
            previous = t
    raise ValueError(f"Truncated history at {path}")


def summarize(name, rows):
    _, ages, temps, densities, speeds = zip(*rows)
    peak = speeds.index(max(speeds))
    return [name, len(rows), min(temps), max(temps), max(temps)-min(temps),
            min(densities), max(densities), max(speeds), ages[peak], rows[peak][0]]


if __name__ == "__main__":
    import sys
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["run", "steps", "min_K", "max_K", "range_K", "min_g_cm3", "max_g_cm3",
                     "peak_out_m_s", "peak_out_yr", "peak_out_step"])
    for label, source in FILES.items():
        writer.writerow(summarize(label, list(samples(source))))
