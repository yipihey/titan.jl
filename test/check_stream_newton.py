"""Locate the cost of failed material, line or angular stages in Run 66."""
from pathlib import Path
import math
import sys

from check_radiation_trace import GAMMA, C2, rows, save
from cloud_retry_cost import flag, stage_groups, linear_summary


def summarize(folder, verified, steps, restart):
    k = int(verified["step"])
    before,after = restart[k-1],restart[k]
    assert verified["angular"]==after["angular"]
    retries = int(after["newton_rejections"])
    assert retries in (0,1) and int(after["error_rejections"])==0
    duration = float(steps[k]["dt"])
    assert float(before["dt_next"])==duration*(1+retries)
    groups = stage_groups(folder)
    assert sum(map(len,groups))==int(verified["solves"])
    closures = {int(r["solve"]):r for r in rows(folder/"closure.csv")}
    angular = {int(r["solve"]):r for r in rows(folder/"angular.csv")}
    calls = rows(folder/"linear.csv")
    peaks = rows(folder/"newton.csv")
    trials = rows(folder/"trials.csv")
    assert sum(int(r["iters"]) for r in calls)==int(steps[k]["gmres"])
    assert all(int(r["step"])==k for r in calls+peaks+trials)
    for r in trials:
        if math.isfinite(float(r["after"])):
            # Two reductions split a norm over 101 blocks of 43 rows.
            # Bound roundoff by one machine epsilon per entry.
            close = math.hypot(float(r["masked"]),float(r["unmasked"]))
            assert math.isclose(close,float(r["after"]),rel_tol=101*43*sys.float_info.epsilon)
    total = retained = failures = 0
    for i,g in enumerate(groups):
        first,last = int(g[0]["solve"]),int(g[-1]["solve"])
        tr = float(g[0]["theta"])==.5
        accepted = i>=len(groups)-2
        h = (GAMMA if tr else C2)*duration*(1 if accepted else 2)
        assert all(float(r["stage_dt"])==h and float(r["theta"])==(.5 if tr else 1.) for r in g)
        assert all(flag(r,"converged")== (int(r["solve"]) in closures) for r in g)
        status = "material"
        for r in g:
            solve = int(r["solve"])
            assert sum(int(x["iters"]) for x in calls if int(x["solve"])==solve)==int(r["gmres"])
            assert max(int(x["iteration"]) for x in peaks if int(x["solve"])==solve)==int(r["niters"])
        if flag(g[-1],"converged"):
            if last not in angular:
                status = "line"
            else:
                status = "ok" if flag(angular[last],"converged") else "angular"
                assert max(float(closures[last][key]) for key in ("thermal","relative"))<=1e-6
        if accepted:
            assert status=="ok" and tr==(i==len(groups)-2)
            retained += sum(int(r["niters"]) for r in g)
        else:
            failures += status!="ok"
        linear = [r for r in calls if first<=int(r["solve"])<=last]
        gmres = sum(int(r["iters"]) for r in linear)
        assert gmres==sum(int(r["gmres"]) for r in g)
        total += gmres
        peak = [r for r in peaks if int(r["solve"])==last][-1]
        rejected = [r for r in trials if status=="material" and int(r["solve"])==last
                    and math.isfinite(float(r["after"]))]
        failed = [r for r in linear if status=="material" and int(r["solve"])==last]
        # Compare the constrained and free parts of the merit with
        # the same line-search threshold. These counts can overlap.
        masked_lw = sum(flag(r,"at_mask") and int(r["row"])==10 for r in rejected)
        masked_over = sum(float(r["masked"])>float(r["threshold"]) for r in rejected)
        free_under = sum(float(r["unmasked"])<=float(r["threshold"]) for r in rejected)
        yield dict(step=k,retained=int(accepted),stage="TR" if tr else "BDF",outcome=status,
                   first=first,last=last,newton=sum(int(r["niters"]) for r in g),gmres=gmres,
                   cauchy=sum(int(r["ncauchy"]) for r in g),last_node=peak["node"],
                   last_row=peak["row"],last_peak=peak["peak"],failed_solve_trials=len(rejected),
                   failed_solve_calls=len(failed),failed_solve_met=sum(flag(r,"met") for r in failed),
                   peak_gap_masked_lw=masked_lw,masked_over=masked_over,free_under=free_under,
                   **linear_summary(linear,40))
    assert total==int(steps[k]["gmres"]) and retained==int(steps[k]["niters"])
    assert failures>=retries and (retries or len(groups)==2)


def check(ref,root,out):
    def keyed(name):
        return {int(r["step"]):r for r in rows(ref/name)}
    steps,restart = keyed("steps.csv"),keyed("restart.csv")
    result = [s for v in rows(root/"verified.csv")
              for s in summarize(root/v["step"],v,steps,restart)]
    assert result
    save(out,result)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:]))
