"""Compare the high-work controller of 5c940226 with four traced Run 60 proposals.

Only for the archived TR-BDF2 examples with no retries, positive errors
and max stage work >=16. Does not apply to a changed trajectory.
"""
import csv
from pathlib import Path
import math
import sys

base = Path(__file__).resolve().parents[1]/"docs/verification/z19-gravity-time"
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_line_work import work


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def measure(folder):
    solver = {int(r["step"]):r for r in rows(folder/"solver.csv")}
    limits = {int(r["step"]):r for r in rows(folder/"limits.csv")}
    for k,d in [(139,"retries/stages/139"),(150,"retries/stages/150"),
                (265,"line-work/krylov/265"),(266,"line-work/krylov/265")]:
        ref,prev = solver[k],solver[k-1]
        trace = [r for r in rows(base/d/"solves.csv") if int(r["step"])==k]
        assert ref["mode"]=="trbdf2" and ref["next_limiter"]=="controller"
        assert ref["rejected_newton"]==ref["rejected_error"]=="0"
        assert all(r["converged"]=="true" for r in trace)
        mid,end = (sum(int(r["niters"]) for r in trace if float(r["theta"])==theta)
                   for theta in (.5,1.))
        assert mid+end==int(ref["newton"]) and min(mid,end)>0
        iterations = max(mid,end)
        cauchy = sum(int(r["ncauchy"]) for r in trace)
        dt,err = float(ref["dt_s"]),float(ref["error_estimate"])
        prior = float(prev["error_estimate"])
        assert iterations>=16 and dt>0 and err>0 and prior>0
        request = .9*err**(-.55)*prior**.20
        ceiling = 1.2 if dt<=1.001*float(prev["dt_s"]) else 1.5
        if err<.15:
            original = 1.2 if cauchy else 1.35
        else:
            original = max(16/iterations,1. if err<.50 else .75)
        proposed = .90 if cauchy else min(.95,max(.85,15/iterations))
        observed = float(limits[k]["outgoing"])
        # Allow rounding of the power evaluations and multiplication by dt.
        assert math.isclose(observed,max(.5,min(request,ceiling,original)),
                            rel_tol=8*sys.float_info.epsilon)
        assert limits[k]["capped"]==limits[k]["outgoing"]
        yield dict(step=k,midpoint=mid,endpoint=end,largest_solve=max(int(r["niters"]) for r in trace),
                   cauchy=cauchy,error=err,request=request,observed=observed,
                   proposed=max(.5,min(request,ceiling,proposed)),
                   next_newton_rejections=solver[k+1]["rejected_newton"])


def exposure(folder):
    """Lower bound on how often growth would be curtailed on the original path."""
    solver = rows(folder/"solver.csv")
    limits = rows(folder/"limits.csv")
    for k,(r,l,w) in enumerate(zip(solver,limits,work(folder,1,len(solver)),strict=True),1):
        assert int(r["step"])==int(l["step"])==w["step"]==k
        # An unrecorded failed endpoint solve would contribute to total
        # Newton work but not the controller's maximum. Exclude extra line
        # calls as well as rejected attempts before using the stage sum.
        if (k==len(solver) or r["mode"]!="trbdf2" or r["next_limiter"]!="controller"
            or w["extra_calls"] or r["rejected_newton"]!="0" or r["rejected_error"]!="0"
            or not 0 < float(r["error_estimate"]) < .15):
            continue
        outgoing = float(l["outgoing"])
        lower = (w["newton"]+1)//2
        # For max stage >=16 the Cauchy branch is capped at 0.90
        # and the remaining branch at most 15/16.
        yield dict(step=k,newton=w["newton"],gas_solves=w["gas_solves"],
                   lower_stage=lower,outgoing=outgoing,
                   certain_cut=int(lower>=16 and outgoing>15/16),
                   next_newton_rejections=solver[k]["rejected_newton"],
                   next_error_rejections=solver[k]["rejected_error"])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if sys.argv[2:] not in ([],["--exposure"]):
        raise ValueError("Expected PREFIX [--exposure]")
    records = list((exposure if sys.argv[2:] else measure)(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
