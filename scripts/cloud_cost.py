"""Measure coupled solver work between saved profiles in a cloud_prefix record.

Each pair of consecutive step numbers defines one (start, end] interval.
The record can grow beyond the last requested step. Recheck the record with
cloud_prefix.py --at-least against the original run before publication.
For an exact continuation use --parent when checking the record and
absolute step numbers here. The branch checkpoint has no solver cost.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from cloud_prefix import history, recorded_span, valid_advance

COUNTS = ("newton", "gmres", "rejected_newton", "rejected_error", "h2_transfers", "h2_reuses")


def intervals(record, edges):
    if len(edges) < 2 or edges[0] < 0 or any(a >= b for a, b in zip(edges, edges[1:])):
        raise ValueError("Select increasing nonnegative profile steps")
    stop = edges[-1]
    origin,_ = recorded_span(record, stop)
    if edges[0] < origin:
        raise ValueError(f"First recorded step is {origin}")
    _, solver = history(record/"solver.csv", ((i, None) for i in range(origin+1, stop+1)))
    _, profiles = history(record/"diagnostics.csv", ((i, None) for i in range(origin,stop+1)))
    precise = "time_lo_s" in profiles[0]
    if precise != ("time_lo_s" in solver[0]):
        raise ValueError("Inconsistent solver and profile clocks")
    def clock(row):
        return float(row["time_s"]), float(row.get("time_lo_s",0))
    for start, end in zip(edges, edges[1:]):
        initial = time = clock(profiles[start-origin])
        durations, times, retried = [], [], []
        totals = dict.fromkeys(COUNTS, 0)
        for i in range(start+1, end+1):
            row, profile = solver[i-origin-1], profiles[i-origin]
            dt, wall = (float(row[k]) for k in ("dt_s", "wall_s"))
            t = clock(row)
            advance = valid_advance(time,t,dt) if precise else (time < t and time[0]+dt == t[0])
            if not (advance and math.isfinite(t[0]) and t == clock(profile) and 0 < dt < math.inf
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
                   clock_increment_s=math.fsum((*time,-initial[0],-initial[1])),
                   min_dt_s=min(durations), max_dt_s=max(durations),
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
