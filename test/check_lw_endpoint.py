"""Check fixed-material corrections and the shared TR prefix of two LW experiments."""
from collections import Counter
from pathlib import Path
import sys

from check_lw_chain import rows, solve_block
from check_lw_moments import write_rows


def verify(control,trial):
    if control is not None:
        same_first_stage(control,trial)
    return corrections(trial)


def same_first_stage(control,trial):
    assert not (control/"steps.csv").exists() and not list(control.glob("checkpoint-*"))
    for name in ("block","shells","incoming"):
        previous=rows(control/(name+".csv"))
        assert previous and previous==rows(trial/(name+".csv"))[:len(previous)]
    old=rows(control/"verification.csv")
    assert len(old)==2 and all(r["theta"]=="0.5" for r in old)
    checks=rows(trial/"verification.csv")
    assert all(all(a[k]==b[k] for k in a if k not in ("time","bytes"))
               for a,b in zip(old,checks[:len(old)],strict=True))


def corrections(trial):
    checks=rows(trial/"verification.csv")
    final,solutions=solve_block(trial)
    count=Counter()
    data=[]
    for n,(r,b,v) in enumerate(zip(rows(trial/"material.csv"),checks,
                                  rows(trial/"incoming.csv"),strict=True),1):
        assert all(r[k]==b[k]==v[k] for k in ("step","solve","theta"))
        assert n==int(r["solve"]) and b["before"]==r["niters"] and r["converged"]=="true"
        assert v["ok"]==v["admissible"]=="true" and b["after"]=="1"
        assert max(float(v[k]) for k in ("trueres","norm","dmax"))<=float(v["tol"])==1e-6
        assert b["status"]=="resolved" and b["dmax"]==v["dmax"]
        step,solve=r["step"],r["solve"]
        root=step,solve,"recorded"
        stage=step,solve,("midpoint" if r["theta"]=="1.0" else "recorded")
        predictor=0
        if r["theta"]=="1.0":
            first,_=solve_block(trial/f"initial-{solve}")
            assert list(first)==[root] and first[root]["status"]=="resolved"
            predictor=int(first[root]["iter"])
        recheck,solved=solve_block(trial/f"check-{solve}",0)
        assert recheck[root]["status"]==final[stage]["status"]=="resolved"
        for x,y in zip(solutions[stage],solved[root],strict=True):
            assert all(x[k]==y[k] for k in x if k not in ("start","iter"))
        count[step]+=int(r["niters"])+int(b["after"])
        data.append(dict(step=step,solve=solve,theta=r["theta"],initial=predictor,
                         after=final[stage]["iter"],gas=r["niters"],check=b["after"],
                         gap=recheck[root]["gap"],bound=recheck[root]["bound"]))
    totals={r["step"]:int(r["niters"]) for r in rows(trial/"steps.csv")}
    assert totals and len(data)==len(final) and dict(count)==totals
    return data


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Enable assertions and supply CONTROL|- TRIAL OUTPUT")
    # Only the full original proposal shares its first stage with CONTROL.
    control=None if sys.argv[1]=="-" else Path(sys.argv[1])
    write_rows(Path(sys.argv[3]),verify(control,Path(sys.argv[2])))
