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
from cloud_retry_cost import C2, GAMMA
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


def held_exposure(trial, factor):
    """Compare the field held by cloud_lw_partition to the joint solution.

    TR records the held field directly. The BDF post-solve block starts
    again from the midpoint, so recover its actual held energy from the
    last resolved initial block instead. Only compare unretried steps.
    """
    verified = corrections(trial)
    steps = rows(trial/"steps.csv")
    durations = {r["step"]:float(r["dt"]) for r in steps}
    assert len(steps) == len(durations)
    for step, saved in zip(steps, rows(trial/"restart.csv"), strict=True):
        assert step["step"] == saved["step"]
        assert saved["newton_rejections"] == saved["error_rejections"] == "0"
    fields = defaultdict(list)
    for r in rows(trial/"shells.csv"):
        fields[r["solve"], int(r["iter"])].append(float(r["E"]))
    for r, material in zip(verified, rows(trial/"material.csv"), strict=True):
        step, solve = r["step"], r["solve"]
        dt = durations[step]
        assert 0 < dt < math.inf
        scale = {"0.5":GAMMA, "1.0":C2}[r["theta"]]
        assert float(material["dt"]) == dt*scale
        held = fields[solve, 0]
        if r["theta"] == "1.0":
            cells = rows(trial/f"initial-{solve}"/"shells.csv")
            held = [float(c["E"]) for c in cells if int(c["iter"]) == r["initial"]]
        corrected = fields[solve, int(r["after"])]
        assert len(held) == len(corrected) == 100
        assert all(0 < x < math.inf for x in held+corrected)
        delta = [abs(a-b) for a,b in zip(held, corrected, strict=True)]
        i = delta.index(max(delta))
        yield dict(step=step, solve=solve, theta=r["theta"], dt=dt, zone=i+1,
                   held=held[i], corrected=corrected[i], peak=max(corrected),
                   relative_to_peak=delta[i]/max(corrected),
                   unshielded_dt_rate=dt*factor*max(corrected),
                   unshielded_dt_difference=dt*factor*delta[i])


if __name__ == "__main__":
    method = held_exposure if sys.argv[1:2] == ["--held"] else measure
    if method is held_exposure:
        sys.argv.pop(1)
    if not __debug__ or len(sys.argv) < 4:
        raise SystemExit("Enable assertions and supply [--held] CONFIG.toml OUTPUT.csv TRIAL...")
    cfg = tomllib.loads(Path(sys.argv[1]).read_text())["radiation"]
    assert cfg["ngroups"] == 6 and cfg["edges_ev"][1:3] == [11.2,13.58993546844375]
    group, factor = band(cfg["edges_ev"])
    assert group == 3
    data = [entry for path in sys.argv[3:] for entry in method(Path(path),factor)]
    assert len({(r["step"], r["solve"], r.get("updates")) for r in data}) == len(data)
    write_rows(Path(sys.argv[2]), data)
