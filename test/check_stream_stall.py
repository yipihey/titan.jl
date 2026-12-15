"""Reconstruct the Cauchy exit gate on verified material stalls.

Only include failed solves whose every iteration used a Cauchy update.
The Euclidean merit is tested before the final max-row and admissibility
checks. A small change on a fallback direction cannot certify convergence.
"""
from collections import Counter
from pathlib import Path
import sys
import tomllib

from check_radiation_trace import rows, save


def stalls(trace, solver):
    verified = {r["step"] for r in rows(trace/"verified.csv")}
    threshold = max(2*solver["newton_tol"],1e-9)
    for s in rows(trace/"stages.csv"):
        if s["outcome"]!="material":
            continue
        step,solve = s["step"],s["last"]
        assert step in verified and s["retained"]=="0"
        def selected(name):
            return [r for r in rows(trace/step/(name+".csv"))
                    if r["step"]==step and r["solve"]==solve]
        result, = selected("solves")
        if int(result["ncauchy"])!=int(result["niters"]):
            continue
        count = int(result["niters"])
        assert count==solver["newton_max_iter"] and result["converged"]=="false"
        accepted = [r for r in selected("cauchy") if r["armijo"]=="true"]
        assert [int(r["iteration"]) for r in accepted]==list(range(1,count+1))
        before,after = float(accepted[0]["before"]),float(accepted[-1]["after"])
        assert all(0<=float(r["after"])<=float(r["before"]) for r in accepted)
        trials = selected("trials")
        assert len(trials)==int(s["failed_solve_trials"])>0
        masked = Counter(int(r["node"]) for r in trials if r["at_mask"]=="true" and r["row"]=="10")
        assert sum(masked.values())==int(s["peak_gap_masked_lw"])
        assert all(float(r["after"])>float(r["threshold"]) for r in trials)
        peak, freq = masked.most_common(1)[0] if masked else (None,0)
        yield dict(step=step,stage=s["stage"],solve=solve,gmres=result["gmres"],
                   searches=len(trials),masked_lw=sum(masked.values()),shell=peak,shell_hits=freq,
                   cauchy=count,strict=sum(r["strict"]=="true" for r in accepted),
                   first=before,final=after,fractional_drop=1-after/before,
                   merit_gate=threshold,cleared=sum(float(r["after"])<=threshold for r in accepted),
                   last_peak=s["last_peak"])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<4:
        raise SystemExit("Enable assertions and supply CONFIG OUTPUT TRACE...")
    solver = tomllib.loads(Path(sys.argv[1]).read_text())["solver"]
    records = [s for root in sys.argv[3:] for s in stalls(Path(root),solver)]
    assert len({(r["step"],r["solve"]) for r in records})==len(records)>0
    save(Path(sys.argv[2]),records)
