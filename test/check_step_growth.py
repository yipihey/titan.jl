"""Compare the high-work controller of 5c940226 with four traced Run 60 proposals.

Only for the archived TR-BDF2 examples with no retries, positive errors
and max stage work >=16. Does not apply to a changed trajectory.
"""
import csv
from pathlib import Path
import math
import sys

base = Path(__file__).resolve().parents[1]/"docs/verification/z19-gravity-time"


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


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    records = list(measure(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
