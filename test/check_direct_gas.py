"""Test the held gas closure on direct rows and the adjacent binary64 energies."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys
import tomllib

from check_exchange_trial import clock, cost, path, proposed
from check_native_retry_work import account
from check_thermal_retry import read, require, measure
from check_exchange_refinement import identical


def probes(rows,lookup):
    # Each probe changes only one energy on a copy. Report the response
    # of the physical gas equation and the fixed-coefficient prediction.
    seen=set()
    for key,points in groupby(rows,lambda r:tuple(int(r[i]) for i in ("call","k","g"))):
        call,k,g=key
        require(key not in seen,"Duplicate group")
        seen.add(key)
        original=lookup[call,k]
        base,lo,hi=points
        require(original["closed"]=="false" and original["combined"]=="false" and
                all(float(base[q])==float(original[q]) for q in ("gas","tol","acoustic","theta","dt")) and
                float(base["E"])==float(original[f"E{g}"]) and
                float(base["group"])==float(original[f"row{g}"]),"Unmatched perturbation baseline")
        E=float(base["E"])
        for d,r in zip((0,-1,1),(base,lo,hi)):
            x=float(r["E"])
            scale=float(r["dt"])/float(r["acoustic"])/float(r["tol"])
            actual=float(r["ratio"])
            require(int(r["shift"])==d and x==(E if not d else math.nextafter(E,d*math.inf))
                    and r["combined"]=="false" and float(r["gas"])==float(r["temp"])
                    and actual==float(r["gas"])*float(r["dt"])/float(r["acoustic"])/float(r["tol"]),
                    "Changed energy or gas ratio")
            if d:
                yield dict(call=call,k=k,g=g,direction=d,ratio=actual,
                           change=actual-float(base["ratio"]),
                           predicted=scale*float(base["slope"])*(x-E))
    require(seen=={(c,k,g) for (c,k),r in lookup.items() if c in (4,5,15,26,40,59,75)
                   and r["closed"]=="false" for g in range(1,7)},"Missing probes")


def audit(source,trial,*,direct=False):
    cfg=tomllib.loads((source/"config.toml").read_text())
    for name in ("config.toml","boundary.toml"):
        require((source/name).read_bytes()==(trial/name).read_bytes(),"Changed input")
    identical(path(source,244),path(trial,244))
    event,=read(trial/"solver.csv")
    end,metrics=cost(trial,clock(path(source,244),precise=True)[1::2],cfg)
    require(end==clock(path(trial,245),precise=True)[1::2] and
            float(event["dt_s"])<=proposed(path(source,244))/2,"Clock or cap changed")
    calls=list(account(trial,event,cfg,newton_only=True))
    status=tomllib.loads((trial/"status.toml").read_text())
    nz=status["nz"]
    tol=cfg["solver"]["newton_tol"]
    lookup={}
    by_call={}
    for i,profile in groupby(read(trial/"gates.csv"),lambda r:int(r["call"])):
        data=list(profile)
        c=calls[i-1]
        require(i not in by_call and len(data) in (nz,2*nz),"Incomplete correction")
        before=measure(data[:nz],c,nz,tol,"before")
        require(before["failures"]>0,"Correction on closed field")
        after=None
        if len(data)==2*nz:
            after=measure(data[nz:],c,nz,tol,"after")
            for prior,r in zip(data[:nz],data[nz:],strict=True):
                require(prior["combined"]==r["combined"] and prior["E1"]==r["E1"],
                        "Changed thermal classification or IR history")
                if prior["combined"]=="false":
                    changed = any(prior[f"E{g}"]!=r[f"E{g}"] for g in range(2,7))
                    require(not changed or (direct and prior["closed"]=="false"),
                            "Unexpected correction on a separate gas row")
                lookup[i,int(r["k"])]=r
        by_call[i]=before,after
    require(len(by_call)==status["thermal_trials_this_process"] and
            sum(b is not None and b["failures"]==0 for _,b in by_call.values())==
            status["thermal_accepted_this_process"],"Another check rejected a trial")
    result=[]
    for i,c in enumerate(calls,1):
        before,after=by_call.get(i,(None,None))
        tested=[r for (j,k),r in lookup.items() if i==j]
        failed=[r for r in tested if r["closed"]=="false"]
        def total(r):
            # For a direct row the total is the gas equation plus the
            # group equations. A combined row already stores that sum.
            value=float(r["temperature"])
            if r["combined"]=="false":
                value+=sum(float(r[f"row{g}"]) for g in range(1,7))
            return abs(value)*float(c["dt"])/float(r["acoustic"])/tol
        result.append(dict(call=i,dt=c["dt"],theta=c["theta"],linear=c["linear_work"],
                     converged=c["converged"],lw_only=c["lw_only"],lw_residual_only=c["lw_residual_only"],
                     before=before and before["ratio"],after=after and after["ratio"],
                     failed=after and after["failures"],
                     direct_failed=sum(r["combined"]=="false" for r in failed) if after else None,
                     total_direct=max((total(r) for r in tested if r["combined"]=="false"),default=None),
                     worst_total=max(map(total,failed),default=None)))
    require(sum(r["linear"] for r in result)==metrics["linear"],"Missing linear work")
    return result,lookup


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("trial",type=Path)
    parser.add_argument("--direct",action="store_true")
    parser.add_argument("--probes",type=Path)
    args=parser.parse_args()
    records,lookup=audit(args.source,args.trial,direct=args.direct)
    if args.probes:
        records=list(probes(read(args.probes),lookup))
    writer=csv.DictWriter(sys.stdout,records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
