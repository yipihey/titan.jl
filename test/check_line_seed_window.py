"""Compare seeded H2 closures, LW exposure and time refinement at a common clock."""
import math
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

from check_growth_window import trajectory
from check_line_seed import audit_step
from check_lw_dose import measure
from cloud_prefix import clock_after
from compare_cloud_states import checkpoint_config, compare, read, verify_same_start
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def snapshot(path):
    config, _, state = read(path, precise=True)
    return SimpleNamespace(config=checkpoint_config(config), state=state)


def inspect(trial, mode, anchor, previous, stop, goals, *, warmup=0):
    start = int(previous["step"])
    steps, end = trajectory(None, trial, start, previous, [stop], anchor=anchor, targets=goals)
    assert len(steps) == len(goals)
    old = snapshot(anchor)
    tol = old.config["solver"]["h2_coupling_tol"]
    starts, events = (list(records(trial/f"{k}.csv")) for k in ("initial", "iterations"))
    dose = []
    for j, r in enumerate(steps):
        n, dt = int(r["step"]), float(r["dt_s"])
        # Rounded j*dt/4 targets can differ in adjacent durations.
        # trajectory has checked each duration against both clock words.
        assert stamp(r,"time") == goals[j]
        assert not int(r["rejected_newton"]) and not int(r["rejected_error"])
        audit_step(r, [a for a in starts if int(a["step"])==n],
                   [a for a in events if int(a["step"])==n], mode, 1, tol, cached=j>0)
        new = snapshot(trial/f"trial-{n}.h5")
        dose.append(measure(n, dt, old, new))
        old = new
    assert all(start < int(r["step"]) <= start+len(steps) for r in starts+events)
    assert all(r["hot"] == 0 for r in dose)
    cost = list(records(trial/"cost.csv"))
    assert 0 <= warmup < len(steps)
    steps, cost, dose = steps[warmup:], cost[warmup:], dose[warmup:]
    starts = [r for r in starts if int(r["step"]) > start+warmup]
    return dict(**summary(f"{mode}-{len(steps)}", steps),
                newton=sum(int(r["accepted_newton"]) for r in steps),
                allocated=sum(int(r["bytes"]) for r in cost),
                compile_s=math.fsum(float(r["compile_s"]) for r in cost),
                seeded=sum(r["used"]=="true" for r in starts),
                lw_envelope=math.fsum(r["peak"] for r in dose),
                lw_held=math.fsum(r["held"] for r in dose)), end


def verify(root, i, folder, out, reference=None):
    previous, stop = [r for r in records(root/"solver.csv") if int(r["step"]) in (i-1, i)]
    base = root/"ck"/f"ck_{i-1:09d}.h5"
    ends, costs, delta = {}, [], []
    for mode in ("native", "mid"):
        anchor = base
        if reference is not None:
            # The tighter experiment must start from the same data and
            # reproduce the independent single-step solve at this tolerance.
            anchor = folder/mode/"initial.h5"
            verify_same_start(base,anchor,refine_lines=True)
            def tol(path):
                return snapshot(path).config["solver"]["h2_coupling_tol"]
            assert tol(anchor)==tol(base)/10
        for parts in (1, 2, 4):
            goals = [clock_after(stamp(previous,"time"), float(stop["dt_s"])*(j/parts))
                     for j in range(1, parts+1)]
            trial = folder/mode/str(parts)
            cost, end = inspect(trial, mode, anchor, previous, stop, goals)
            costs.append(cost)
            ends[mode,parts] = end
            if reference is not None:
                old = reference/mode/str(parts)/end.name
                for diff in compare(old,end,refine_lines=True):
                    delta.append(dict(reference=f"{mode}-{parts}-original",
                                      case=f"{mode}-{parts}",**diff))
            if parts == 1:
                other = (folder/"seed"/f"{mode}-1-1"/end.name if reference is None
                         else reference/"tight"/f"{mode}-1-10"/end.name)
            elif parts == 2:
                first, _ = records(trial/"sequence.csv")
                _, other = inspect(folder/mode/"restart", mode, trial/f"trial-{i}.h5",
                                   first, dict(stop,dt_s=first["dt_s"]), goals[1:])
            else:
                continue
            subprocess.run(["h5diff", "-q", end, other], check=True)
    for (mode,parts), end in ends.items():
        refs = []
        if parts > 1:
            refs.append((mode, parts//2))
        if mode == "mid":
            refs.append(("native", parts))
        for ref, count in refs:
            for diff in compare(ends[ref,count], end):
                delta.append(dict(reference=f"{ref}-{count}",case=f"{mode}-{parts}",**diff))
    out.mkdir()
    save(out/"refinement.csv", costs)
    save(out/"profiles.csv", delta)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    root, i, folder, out, *extra = sys.argv[1:]
    verify(Path(root), int(i), Path(folder), Path(out), *map(Path,extra))
