"""Compare conditioned and original equations at identical accepted clocks."""
from pathlib import Path
import sys

from check_ir_mixed_trial import mixed_contract
from check_scatter_window import clock, clock_after, rows, save, snapshot
from compare_cloud_states import differences


def compare(parent, trial, origin):
    control={int(row["step"]):row for row in rows(parent/"steps.csv")}
    steps=rows(trial/"steps.csv")
    start=int(steps[0]["step"])-1
    initial,contract=mixed_contract(start,restart=(origin,parent))
    _,original=mixed_contract(origin)
    previous=initial.time,initial.time_lo
    for n,r in enumerate(steps,start+1):
        assert int(r["step"])==n
        dt=float(r["dt"])
        assert dt==float(control[n]["dt"]) and dt>0
        assert clock_after(previous,dt)==clock(r)==clock(control[n])
        a=snapshot(parent/f"checkpoint-{n}",original)
        b=snapshot(trial/f"checkpoint-{n}",contract)
        assert a.config==b.config==initial.config
        assert (a.time,a.time_lo)==(b.time,b.time_lo)==clock(r)
        previous=clock(r)
        left,right=a.state,b.state
        assert left.keys()==right.keys() and left["r"]==right["r"]==initial.state["r"]
        low=left["ir_lo"],right["ir_lo"]
        for key in left:
            yield dict(step=n,time_lo=a.time_lo,**differences(a.time,key,left[key],right[key],
                       low if key in ("E","E_1") else None))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected REFERENCE TRIAL ORIGIN NEW_CSV")
    out=Path(sys.argv[4])
    assert not out.exists()
    save(out,list(compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))))
