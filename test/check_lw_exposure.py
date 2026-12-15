"""Measure weak-band sensitivity on recorded Run 66 fixed-material solves.

The comparisons use the full proposed duration, even for a stage.
They are exposure scales at frozen conditions, never an integration
of independent Newton iterates or a bound on the coupled response.
"""
from collections import defaultdict
import math
from pathlib import Path
import sys
import tomllib

from check_lw_endpoint import corrections, rows, write_rows
from lw_budget import band


def measure(trial, factor):
    verified = corrections(trial)
    step, = rows(trial/"steps.csv")
    dt = float(step["dt"])
    assert 0 < dt < math.inf and verified
    shells = defaultdict(list)
    for r in rows(trial/"shells.csv"):
        assert r["step"] == step["step"]
        shells[r["solve"], int(r["iter"])].append(float(r["E"]))
    stages = {(r["solve"], int(r["iter"])): r for r in rows(trial/"block.csv")}
    for r in verified:
        solve, last = r["solve"], int(r["after"])
        ref = shells[solve, last]
        assert len(ref) == 100 and min(ref) > 0 and math.isfinite(max(ref))
        # Include the initial field. If it passed, no update was needed.
        for i in range(min(1, last) + 1):
            values = shells[solve, i]
            row = stages[solve, i]
            delta = [abs(x-y) for x,y in zip(values, ref, strict=True)]
            assert all(0 < x < math.inf for x in values)
            yield dict(step=step["step"], solve=solve, theta=r["theta"], start=row["start"],
                       updates=i, resolved_after=last, dt=dt, peak=max(ref),
                       max_diff=max(delta), relative_to_peak=max(delta)/max(ref),
                       unshielded_dt_rate=dt*factor*max(ref),
                       unshielded_dt_difference=dt*factor*max(delta),
                       thin_failures=row["failures"], thin_defect=row["gap"],
                       gas_change=row["gas_change"])


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) < 4:
        raise SystemExit("Enable assertions and supply CONFIG.toml OUTPUT.csv TRIAL...")
    cfg = tomllib.loads(Path(sys.argv[1]).read_text())["radiation"]
    assert cfg["ngroups"] == 6 and cfg["edges_ev"][1:3] == [11.2,13.58993546844375]
    group, factor = band(cfg["edges_ev"])
    assert group == 3
    data = [entry for path in sys.argv[3:] for entry in measure(Path(path),factor)]
    assert len({(r["step"], r["solve"], r["updates"]) for r in data}) == len(data)
    write_rows(Path(sys.argv[2]), data)
