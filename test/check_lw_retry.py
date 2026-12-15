"""Validate the predictor and every Newton direction for each step 73 replay."""
import math
from pathlib import Path
import sys

from check_lw_incoming import audit
from check_lw_moments import write_rows
from check_stream_lw_blocks import check, rows


def probe(folder, budget=8):
    return check(folder, None, 1e-6, "Val{:response}()", budget=budget)


def retry(folder, parent, divisor):
    before, _, _ = probe(folder/"before", 0)
    start, = before
    if divisor == 1:
        # A cold restart can change the H2 transfer count. Require
        # identical LW equations and proposals in all 100 shells.
        previous = rows(parent/"shells.csv")[-100:]
        repeated = rows(folder/"before"/"shells.csv")
        assert start["status"] == "infeasible_direction" and start["node"] == "59"
        for a,b in zip(previous,repeated,strict=True):
            assert all(a[k] == b[k] for k in a if k != "solve")
    proposal = float(rows(parent/"restart.csv")[-1]["dt_next"])
    stages = rows(folder/"proposals.csv")
    log, last, _ = probe(folder)
    assert len(stages) == len(last)
    gamma = 2-math.sqrt(2)
    for i,(stage,key) in enumerate(zip(stages,last,strict=True),1):
        assert key == (stage["step"],str(i),"recorded")
        assert int(stage["solve"]) == i and stage["pass"] == "1"
        assert float(stage["proposal"]) == proposal and int(stage["divisor"]) == divisor
        theta = float(stage["theta"])
        assert theta in (0.5,1.0) and theta == float(last[key]["theta"])
        factor = gamma if theta==0.5 else (1-gamma)/(2-gamma)
        assert float(stage["dt"]) == factor*(proposal/divisor)
    assert all(x["status"]=="resolved" for x in last.values())
    verified = len(audit(folder,predicted=True))
    assert verified == len(stages)
    accepted = rows(folder/"steps.csv")
    assert len(accepted) == divisor
    for k,row in enumerate(accepted,73):
        assert int(row["step"]) == k and float(row["dt"]) == proposal/divisor
        # A line-field refresh may require several solves in a stage.
        phases = [float(s["theta"]) for s in stages if int(s["step"]) == k]
        assert phases == sorted(phases) and set(phases) == {0.5,1.0}
    assert set(int(s["step"]) for s in stages) == set(range(73,73+divisor))
    return dict(divisor=divisor,dt=proposal/divisor,initial=start["delta"],
                predicted=log[0]["delta"],initial_min=start["lowest"],initial_shell=start["node"],
                accepted=len(accepted),verified=verified,updates=sum(int(v["iter"]) for v in last.values()),
                newton=sum(int(x["niters"]) for x in accepted),
                gmres=sum(int(x["gmres"]) for x in accepted),
                error_max=max(float(x["err_est"]) for x in accepted),
                escaped=math.fsum(float(x["escaped_erg"]) for x in accepted))


if __name__ == "__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Enable assertions and supply WINDOW_PATH TRIALS OUTPUT")
    parent,root,out=map(Path,sys.argv[1:])
    write_rows(out,[retry(root/k,parent,d) for k,d in (("full",1),("half",2),("quarter",4))])
