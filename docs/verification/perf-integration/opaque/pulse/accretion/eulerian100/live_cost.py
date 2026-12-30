"""Compare fresh Eulerian and Run 108 collapse logs at common gas densities."""
import csv
import sys
from math import pi, sqrt
from pathlib import Path

from collapse import MH
from compare import history, rows, summarize
from gravity import G


def windows(root, nz, thresholds):
    other = nz == 100
    diag = rows(root / ("steps_eulerian.csv" if other else "diagnostics.csv"))
    if other:
        import subprocess
        raw = subprocess.check_output(["h5dump", "-y", "-m", "%.17g", "-d", "/state/rho",
                                       "-s", "0", "-c", "1", root/"ck/ck_0000000.h5"], text=True)
        initial = float(raw.split("DATA {")[1].split("}")[0])
    else:
        initial = MH * 10**float(next(diag)["logn_c"])
    freefall = sqrt(3*pi/(32*G*initial))
    track = history(root)
    clock = 0.
    index = 0
    for n, (r, d) in enumerate(zip(track, diag), 1):
        if n != r["step"] or n != int(float(d["step"])):
            raise ValueError("history gap")
        clock += r["dt"]
        rho = float(d["rho_c"]) if other else MH * 10**float(d["logn_c"])
        if rho < thresholds[index]:
            continue
        if index:
            yield [nz, thresholds[index-1], thresholds[index],
                   freefall, clock/freefall, *summarize(track[start:n], lower, rho)]
        start, lower = n, rho
        index += 1
        if index == len(thresholds):
            return
        if rho >= thresholds[index]:
            raise ValueError("unresolved density interval")


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("nz low high tff0_s end_t_over_tff0 first last count start_rho end_rho end_T_K years mean_dt_s median_dt_s mean_wall_s median_wall_s total_wall_s sim_s_per_wall_s mean_iters rejects".split())
    targets = [1e-17, 1e-15, 1e-13, 1e-12, 1e-11, 1e-8, 1e-3]
    other, parent, grid = map(Path, sys.argv[1:])
    early = [3e-18, 6e-18]
    for root, nz in [(other, 100), (parent, 209), (grid, 233)]:
        for sample in windows(root, nz, early):
            writer.writerow([f"{x:.9g}" for x in sample])
    for pair in zip(windows(other, 100, targets), windows(parent, 209, targets)):
        for sample in pair:
            writer.writerow([f"{x:.9g}" for x in sample])
