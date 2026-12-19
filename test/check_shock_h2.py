"""Connect the controlling H₂ curvature term to the accepted shell budget."""
import argparse
import math
from pathlib import Path

from check_cloud_error import GAMMA, C2, split_winner
from check_h2_turnover import contribution, history
from cloud_prefix import curvature
from cloud_spectrum import check
from compare_projection_window import records, save


def analyze(winners,stages):
    data = iter(stages)
    previous = None
    for peak in winners:
        curvature(peak)
        check(peak["family"]=="x" and peak["component"]=="2","Expected H₂")
        if int(peak["accepted"])==0:
            continue
        dt = float(peak["dt"])
        step,k = int(peak["step"]),int(peak["k"])
        a,b = ({key:float(v) for key,v in next(data).items()} for _ in range(2))
        for r,theta,part in ((a,.5,GAMMA),(b,1.,C2)):
            check(all(map(math.isfinite,r.values())) and (r["step"],r["k"])==(step,k)
                  and r["dt"]==part*dt and r["theta"]==theta,"Wrong stage")
            storage = (r["mass"]*r["fraction"]-r["previous_mass"]*r["previous_fraction"])/r["dt"]
            check(storage-r["advection"]-r["mixing"]-r["chemistry"]==r["residual"],"Changed H₂ row")
        history(a,b)
        x0,xg,x1 = (float(peak[key]) for key in ("before","mid","after"))
        check((a["previous_fraction"],a["fraction"],b["fraction"])==(x0,xg,x1),"Different trajectory")
        check(previous is None or previous==(step-1,k,x0),"Noncontiguous trajectory")
        previous = step,k,x1
        parts = contribution(a,b,x0,x1)
        split = split_winner(peak)
        yield dict(step=step,shell=k,dt_s=dt,x0=x0,xg=xg,x1=x1,T=b["T"],
                   **parts,log_term=split["log_term"],stage_term=split["stage_term"])
    check(next(data,None) is None,"Extra stages")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("winners",type=Path)
    parser.add_argument("stages",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for the independent budget check")
    save(args.out,analyze(records(args.winners),records(args.stages)))
