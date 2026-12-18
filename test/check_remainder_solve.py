"""Check accepted remainder changes against independent step budgets."""
from math import fsum
from pathlib import Path
import sys

from check_precision_defect import report
from check_radiation_trace import GAMMA, C2, B
from check_thermal_grid import profiles
from cloud_ledger_balance import consistent
from cloud_retry_cost import flag
from compare_projection_window import records, save


def trace(folder,parts):
    seq=list(records(folder/"sequence.csv"))
    audit=list(records(folder/"remainders.csv"))
    assert len(seq)==parts
    for s,r,tr,end in zip(seq,records(folder/"radiation.csv"),audit[::2],audit[1::2],strict=True):
        assert s["step"]==r["step"] and s["rejected_newton"]==s["rejected_error"]=="0"
        dt=float(s["dt_s"])
        integral=[]
        for row,theta,duration,h in ((tr,.5,GAMMA*dt,GAMMA*dt*(1+B)),(end,1.,C2*dt,C2*dt)):
            assert float(row["theta"])==theta and float(row["dt"])==duration
            installed=flag(row,"installed")
            assert 0<float(row["change"])<=1e-6 and 0<=int(row["limited"])<=int(row["count"])
            if installed:
                assert flag(row,"closed") and 0<=float(row["after"])<float(row["before"])
            integral.append(h*float(row["after" if installed else "before"]))
            yield dict(parts=parts,step=s["step"],**row)
        actual=float(r["absolute_erg"])
        # Two stage sums of 606 magnitudes versus the native interleaved sum.
        consistent(fsum(integral),actual,actual,2*101*6+2)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this verification")
    root,data,out=map(Path,sys.argv[1:4])
    parts=tuple(map(int,sys.argv[4:]))
    assert parts and parts==tuple(2**i for i in range(len(parts)))
    cases=list(r for p in parts for r in trace(data/"low"/str(p),p))
    paths,_=report(root,data/"low",out,1143,parts,span=3,observed=False)
    save(out/"trials.csv",cases)
    save(out/"paired.csv",(dict(parts=p,**row) for p in parts
         for row in profiles(data/"probe"/str(p)/paths[str(p)].name,paths[str(p)])))
