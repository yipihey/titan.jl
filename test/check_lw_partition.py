"""Account for predictor and full joint checks on verified LW trials."""
from collections import defaultdict
from pathlib import Path
import sys

from check_lw_convergence import comparison
from check_lw_endpoint import corrections
from check_stream_lw_stage import native, rows, save


def step_work(trial, mode):
    updates_by_step = defaultdict(list)
    counts = defaultdict(int)
    for r in corrections(trial):
        updates_by_step[r["step"]].append(r)
    for r in rows(trial/"material.csv"):
        counts[r["step"]] += int(r["gmres"])
    assert counts.keys() == updates_by_step.keys()
    for step, timing, restart in zip(rows(trial/"steps.csv"), rows(trial/"cost.csv"),
                                     rows(trial/"restart.csv"), strict=True):
        key = step["step"]
        assert key == timing["step"] == restart["step"]
        assert restart["newton_rejections"] == restart["error_rejections"] == "0"
        updates = updates_by_step.pop(key)
        duration = float(step["dt"])
        assert duration > 0
        # GMRES for the incoming test itself can dominate after partitioning.
        predictor = counts.pop(key)
        total = int(step["gmres"])
        assert 0 <= predictor <= total
        yield dict(step=int(key),mode=mode,dt=duration,checks=len(updates),
                   predictor_gmres=predictor,check_gmres=total-predictor,
                   total_gmres=total,newton=step["niters"],ir_calls=step["calls"],
                   initial_updates=sum(int(r["initial"]) for r in updates),
                   post_updates=sum(int(r["after"]) for r in updates),
                   seconds=timing["time"],compile_s=timing["compile"])
    assert not counts and not updates_by_step


def compare(ordinary, held, out):
    profiles, work = [], []
    for mode, trial in (("endpoint",ordinary), ("partition",held)):
        step, = rows(trial/"steps.csv")
        item, = step_work(trial,mode)
        work.append(item)
        config, clock, state = native(trial,item["step"])
        assert clock == (float(step["time"]),float(step["time_lo"]))
        identity = (item["step"],config,clock,item["dt"],state["r"])
        if mode == "endpoint":
            ref, reference = identity, state
        else:
            assert ref == identity
            for row in comparison([state,reference]):
                row["coarse"],row["fine"] = mode,"endpoint"
                del row["ratio_to_previous"]
                profiles.append(row)
    out.mkdir()
    save(out/"profiles.csv",profiles)
    save(out/"work.csv",work)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Enable assertions and supply ENDPOINT PARTITION OUTPUT or --work PARTITION OUTPUT.csv")
    if sys.argv[1] == "--work":
        save(Path(sys.argv[3]),list(step_work(Path(sys.argv[2]),"partition")))
    else:
        compare(*map(Path,sys.argv[1:]))
