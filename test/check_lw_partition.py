"""Compare one-step predictions only after the full joint checks have passed."""
from pathlib import Path
import sys

from check_lw_convergence import comparison
from check_lw_endpoint import corrections
from check_stream_lw_stage import native, rows, save


def compare(ordinary, held, out):
    profiles, work = [], []
    for mode, trial in (("endpoint",ordinary), ("partition",held)):
        step, = rows(trial/"steps.csv")
        timing, = rows(trial/"cost.csv")
        updates = corrections(trial)
        assert updates and step["step"] == timing["step"] == updates[0]["step"]
        k = int(step["step"])
        config, clock, state = native(trial,k)
        assert clock == (float(step["time"]),float(step["time_lo"]))
        duration = float(step["dt"])
        assert duration > 0
        if mode == "endpoint":
            ref = (k,config,clock,duration,state["r"])
            reference = state
        else:
            assert ref == (k,config,clock,duration,state["r"])
            for row in comparison([state,reference]):
                row["coarse"],row["fine"] = mode,"endpoint"
                del row["ratio_to_previous"]
                profiles.append(row)
        # GMRES for the incoming test itself can dominate after partitioning.
        predictor = sum(int(r["gmres"]) for r in rows(trial/"material.csv"))
        total = int(step["gmres"])
        assert 0 <= predictor <= total
        work.append(dict(step=k,mode=mode,dt=duration,checks=len(updates),
                         predictor_gmres=predictor,check_gmres=total-predictor,
                         total_gmres=total,newton=step["niters"],ir_calls=step["calls"],
                         initial_updates=sum(int(r["initial"]) for r in updates),
                         post_updates=sum(int(r["after"]) for r in updates),
                         seconds=timing["time"],compile_s=timing["compile"]))
    out.mkdir()
    save(out/"profiles.csv",profiles)
    save(out/"work.csv",work)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Enable assertions and supply ENDPOINT PARTITION OUTPUT")
    compare(*map(Path,sys.argv[1:]))
