"""Measure coupled solver work between saved profiles in a cloud_prefix record.

Each pair of consecutive step numbers defines one (start, end] interval.
The record can grow beyond the last requested step. Recheck the record with
cloud_prefix.py --at-least against the original run before publication.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_prefix import history, recorded_stop

COUNTS = ("newton", "gmres", "rejected_newton", "rejected_error", "h2_transfers", "h2_reuses")


def intervals(record, edges):
    if len(edges) < 2 or edges[0] < 0 or any(a >= b for a, b in zip(edges, edges[1:])):
        raise ValueError("Select increasing nonnegative profile steps")
    stop = edges[-1]
    recorded_stop(record, stop)
    _, solver = history(record/"solver.csv", ((i, None) for i in range(1, stop+1)))
    _, profiles = history(record/"diagnostics.csv", ((i, None) for i in range(stop+1)))
    for start, end in zip(edges, edges[1:]):
        initial = time = float(profiles[start]["time_s"])
        durations, times, retried = [], [], []
        totals = dict.fromkeys(COUNTS, 0)
        for i in range(start+1, end+1):
            row, profile = solver[i-1], profiles[i]
            dt, t, wall = (float(row[k]) for k in ("dt_s", "time_s", "wall_s"))
            if not (time < t < math.inf and time+dt == t and t == float(profile["time_s"])
                    and dt == float(profile["dt_s"]) and 0 < wall < math.inf):
                raise ValueError(f"Inconsistent clock or timing at step {i}")
            time = t
            durations.append(dt)
            times.append(wall)
            for key in COUNTS:
                count = int(row[key])
                if count < 0:
                    raise ValueError(f"Negative {key} at step {i}")
                totals[key] += count
            if int(row["rejected_newton"]) or int(row["rejected_error"]):
                retried.append(wall)
        # At late epochs a single accepted dt can be smaller than a clock tick.
        duration, wall = math.fsum(durations), math.fsum(times)
        yield dict(from_step=start, to_step=end, accepted=end-start, duration_s=duration,
                   clock_increment_s=time-initial, min_dt_s=min(durations), max_dt_s=max(durations),
                   wall_s=wall, simulated_s_per_wall_s=duration/wall, retried_steps=len(retried),
                   wall_s_on_retried_steps=math.fsum(retried), accepted_newton=totals.pop("newton"),
                   **totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("edges", nargs="+", type=int)
    args = parser.parse_args()
    rows = list(intervals(args.record, args.edges))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
