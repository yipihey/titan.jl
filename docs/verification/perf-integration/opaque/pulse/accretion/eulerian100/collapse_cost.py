"""Time the density crossings verified by collapse.py before the step 681 fork."""
import csv
import sys
from pathlib import Path

from compare import history, rows, summarize


def costs(root, nz):
    crossing = {float(r["rho_cgs"]): (int(r["right"]), float(r["rho1"]))
                for r in rows(Path(__file__).with_name("collapse.csv")) if int(r["nz"]) == nz}
    track = history(root, crossing[1e-3][0])
    for lo, hi in [(1e-15, 1e-11), (1e-11, 1e-8), (1e-8, 1e-3)]:
        first, start = crossing[lo]
        last, end = crossing[hi]
        steps = [r for r in track if first < r["step"] <= last]
        if len(steps) != last - first:
            raise ValueError("incomplete crossing history")
        yield [nz, lo, hi, *summarize(steps, start, end)]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("nz low high first last count start_rho end_rho end_T_K years mean_dt_s median_dt_s mean_wall_s median_wall_s total_wall_s sim_s_per_wall_s mean_iters rejects".split())
    for root, nz in zip(sys.argv[1:], (100, 209), strict=True):
        for row in costs(Path(root), nz):
            writer.writerow([f"{x:.8g}" for x in row])
