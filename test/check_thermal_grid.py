"""Compare gas recovery at one, two and four equal intervals on Run 98."""
from collections import Counter
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from check_hot_proposal import exposures, targets
from check_hot_recovery import reference
from check_lw_cycle import estimates
from cloud_ray_balance import history
from cloud_spectrum import check, checkpoint
from compare_cloud_states import compare, differences
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def trace(folder,steps):
    n=len(steps)
    changes=folder/"changes.csv"
    attempts=list(records(changes)) if changes.exists() else []
    calls=list(records(folder/"returns.csv"))
    if n>1:
        row,=records(folder/"trace.csv")
        check(int(row["parts"])==n and int(row["candidates"])==len(attempts)
              and len(calls)==int(row["decisions"])
              and len(list(records(folder/"errors.csv")))==int(row["estimates"]),
              "Partial refinement records")
    counts=Counter(int(r["call"]) for r in attempts if r["possible"]=="true")
    check(len(calls)==sum(int(r["thermal_trials"]) for r in steps) and
          sum(int(r["niters"]) for r in calls)==sum(int(r["accepted_newton"]) for r in steps)
          and int(calls[-1]["gmres"])==sum(int(r["gmres"]) for r in steps),
          "Changed solver work")
    check([int(r["call"]) for r in calls]==list(range(1,len(calls)+1)) and
          all(int(r["call"]) in range(1,len(calls)+1) and
              r["possible"]==r["closed"] and
              (abs(float(r["ratio"]))<=1)==(r["closed"]=="true") and
              all(r[k]==calls[int(r["call"])-1][k] for k in ("dt","theta"))
              for r in attempts),"Missing or inconsistent solver call")
    return dict(returns=len(calls),rounded_calls=len(counts),rounded_shells=sum(counts.values()))


def profiles(left,right,**flags):
    rows=list(compare(left,right,**flags))
    yield from rows
    shells,=(r["entries"] for r in rows if r["field"]=="rho")
    def rays(path):
        a,b,c,d=history(path,shells)
        return list(map(float,a+b)),list(map(float,c+d))
    x,a=rays(left)
    y,b=rays(right)
    yield differences(rows[0]["time_s"],"ir_history",x,y,(a,b))


def lw_history(root,name,steps,folder=None,*,start=None):
    previous=checkpoint(root,665) if start is None else start
    for r in steps:
        k=int(r["step"])
        path=checkpoint(root,k) if folder is None else folder/f"trial-{k}.h5"
        row,=exposures(previous,{name:path},float(r["dt_s"]))
        yield dict(step=k,**row)
        previous=path


def audit(data,out):
    root=data/"retry"
    prev,step,_=reference(root)
    first=next(iter(records(root/"pin/diagnostics.csv")))
    original=reference_window(root/"pin",660,668,slice_clock=stamp(first,"time"))[5:7]
    check(step==original[0] and original[0]["dt_s"]==original[1]["dt_s"],"Unequal halves")
    dt=2*float(step["dt_s"])
    stages=[r for r in records(root/"pin/h2_stages.csv") if r["step"] in ("666","667")]
    check([(r["step"],r["stage"]) for r in stages]==
          [(k,s) for k in ("666","667") for s in ("midpoint","endpoint")],"Missing stage")
    work=[dict(summary("managed-2",original),accepted_gmres=sum(int(r["gmres"]) for r in stages),
               returns=None,rounded_calls=None,rounded_shells=None)]
    paths={}
    errors=[]
    exposure=list(lw_history(root,"managed-2",original))
    for n in (1,2,4):
        folder=data/"rounded" if n==1 else data/"finer"/f"parts-{n}"
        grid=targets(stamp(prev,"time"),dt,n)
        steps,end=trajectory(root,folder,665,prev,original,targets=grid)
        check(len(steps)==n and all(stamp(r,"time")==t and
              int(r["rejected_error"])==int(r["rejected_newton"])==0
              for r,t in zip(steps,grid,strict=True)),
              "Expected equal accepted intervals")
        if n==2:
            # Retry counters can differ. Check the complete physical state
            # including both IR words, the old angular history and H₂ levels.
            subprocess.run(["h5diff","-q",checkpoint(root,666),folder/"trial-666.h5",
                            "/state","/state"],check=True)
        row=summary(folder.name,steps)
        check(row["duration_s"]==dt,"Changed duration")
        work.append(dict(row,accepted_gmres=row["gmres"],**trace(folder,steps)))
        paths[n]=end
        errors.extend(estimates(folder))
        exposure.extend(lw_history(root,folder.name,steps,folder))
    for row in work:
        del row["wall_s"]
    save(out/"work.csv",work)
    save(out/"errors.csv",errors)
    save(out/"exposure.csv",exposure)
    pairs=[("managed-2",checkpoint(root,667),2),("rounded",paths[1],2),("parts-2",paths[2],4)]
    save(out/"profiles.csv",(dict(reference=name,trial=f"parts-{n}",**row)
                              for name,path,n in pairs for row in profiles(path,paths[n])))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    data,out=map(Path,sys.argv[1:])
    out.mkdir()
    audit(data,out)
