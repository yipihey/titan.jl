"""Match the Lyman–Werner flux audit to local chemical rates and step costs.

python3 -B scripts/lw_budget.py RUN THIN_DIR/summary.csv > lw.csv
Use one contiguous interval from scripts/thin_flux.jl on the managed run.
"""
from bisect import bisect_left
import csv
import math
from pathlib import Path
import struct
import sys
import tomllib

from cloud_chemistry import rate, CHANNELS
from force_window import frames_for_steps


def band(edges):
    # Same convention as GroupPhotoTable. At a boundary take the lower band.
    if len(edges) < 2 or not all(0 < e < math.inf for e in edges) or not all(
            b > a for a, b in zip(edges, edges[1:])):
        raise ValueError("Expected increasing, positive photon energy edges")
    i = bisect_left(edges, 12.4)
    if not 0 < i < len(edges):
        raise ValueError("Expected a finite interior Lyman–Werner band")
    width = (edges[i]-edges[i-1])*1.602176634e-12/6.62607015e-27
    # PrimordialNet forward coefficient with shielding set to its upper bound 1.
    return i+1, 1.38e-12*2.99792458e10/(4*math.pi*1e-21*width)


def contribution(frame, k):
    values = {key:rate(frame,key,k) for key in CHANNELS}
    total = math.fsum(map(abs,values.values()))
    return abs(values["lw"])/total if total else None


def budgets(root, summary):
    edges = tomllib.loads((root/"config.toml").read_text())["radiation"]["edges_ev"]
    g, factor = band(edges)
    with summary.open() as io:
        data = [r for r in csv.DictReader(io) if int(r["group"]) == g]
    if not data:
        raise ValueError("Missing Lyman–Werner group")
    first, last = int(data[0]["step"]), int(data[-1]["step"])
    with (root/"solver.csv").open() as io:
        solver = {int(r["step"]):r for r in csv.DictReader(s for s in io if s.endswith("\n"))
                  if first <= int(r["step"]) <= last}
    for (frame, step), row in zip(frames_for_steps(root, first, last), data, strict=True):
        i = int(step["step"])
        cost = solver[i]
        t = float(step["t_s"])
        if (int(row["step"]) != i or row["file"] != f"ck_{i:09d}.h5" or
                t != float(row["time_s"]) or t != float(cost["time_s"]) or
                float(step["dt_s"]) != float(cost["dt_s"])):
            raise ValueError(f"Unmatched state at step {i}")
        peak = float(row["peak"])
        energy = frame[f"logE_{g}"]
        if (len(energy)-1 != int(row["interior"]) or not 0 < peak < math.inf or
                struct.pack("<f",math.log10(peak)) != struct.pack("<f",max(energy))):
            raise ValueError(f"Inconsistent band energy at step {i}")
        parts = [contribution(frame,k) for k in range(len(energy))]
        active = [k for k,x in enumerate(parts) if x is not None]
        worst = max(active,key=parts.__getitem__) if active else None
        yield dict(step=i,time_s=t,dt_s=cost["dt_s"],gmres=cost["gmres"],
                   rejected_newton=cost["rejected_newton"],wall_s=cost["wall_s"],
                   group=g,peak=peak,thin=row["thin"],face=row["face"],
                   defect_over_peak=row["over_peak"],max_relative=row["max_relative"],
                   forward_bound_s_inv=factor*peak,dt_forward_bound=factor*peak*float(cost["dt_s"]),
                   active_zones=len(active),max_lw_zone=None if worst is None else worst+1,
                   max_lw_share=None if worst is None else parts[worst],central_lw_share=parts[0])


if __name__ == "__main__":
    writer = None
    for row in budgets(*map(Path,sys.argv[1:])):
        if writer is None:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
