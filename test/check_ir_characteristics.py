"""Verify characteristic replays and project their storage on the archived clocks."""
from bisect import bisect_right
from decimal import localcontext
from itertools import accumulate
import math
from pathlib import Path
import sys

from check_radiation_trace import B, C2, GAMMA, rows, save
from cloud_ir_balance import C_LIGHT
from cloud_ir_subdivide import geometry
from cloud_prefix import clock, clock_after, file_digest, pinned_provenance
from cloud_ray_balance import ray_grid


def sizes(r,intervals):
    # Every directed segment contributes one current profile. At each
    # previous time boundary, a knot travelled downstream from each
    # segment entrance. Count all that are still on their chords.
    # This overcounts if two breakpoints coincide exactly.
    distances=sorted(d for _,_,lengths,_ in geometry(r,1,len(r)-1)
                     for d in accumulate([*reversed(lengths),*lengths]))
    n=len(distances)
    for i in range(len(intervals)):
        count=n
        age=0.
        for k in range(i,-1,-1):
            age+=intervals[k]
            if age>=distances[-1]:
                break
            count+=n-bisect_right(distances,age)
        yield count


def forecast(root,pin,r,trial):
    pinned_provenance(root,pin,range(760))
    previous=(0.,0.)
    intervals=[]
    for i,x in enumerate(rows(root/"solver.csv")[:759],1):
        step,t,dt,lo=clock(root/"ck"/f"ck_{i:09d}.h5",precise=True)
        assert step==int(x["step"])==i and dt==float(x["dt_s"]) and x["mode"]=="trbdf2"
        assert clock_after(previous,dt)==(t,lo)
        previous=t,lo
        intervals.extend((GAMMA*dt*(1+B)*C_LIGHT,C2*dt*C_LIGHT))
    assert len(intervals)==1518
    predicted=list(sizes(r,intervals))
    for row in trial:
        if row["bins"]=="1":
            i=int(row["stage"])-1
            assert intervals[i]==float(row["h"]) and predicted[i]==int(row["pieces"])
    pinned_provenance(root,pin,range(760))
    return [dict(step=i+1,tr=a,bdf=b,live_bytes=(a+b)*32)
            for i,(a,b) in enumerate(zip(predicted[::2],predicted[1::2],strict=True))]


def audit(root,pin,reference,trial,out):
    r=ray_grid(root/"ck/ck_000000000.h5")[1]
    data=rows(out/"cloud.csv")
    checks=rows(out/"trial.csv")
    stages=[x for x in rows(reference/"stages.csv") if x["method"]=="constant"]
    assert len(stages)==226
    # Use the same emitted-energy scale and 64-ulp roundoff allowance
    # as the independent chord comparison in check_ir_bath_report.py.
    rounding=64*math.ulp(1.)
    for x,y,z in zip(data,stages,checks,strict=True):
        assert x["bins"]==y["bins"]==z["bins"] and x["stage"]==y["stage"]==z["stage"]
        assert float(x["h"])==C_LIGHT*float(y["seconds"])
        assert float(x["low"])+float(x["bath"])>=0
        assert max(abs(float(x[k])) for k in ("gap","shell","absolute"))<=rounding
        assert int(z["prepared"])<=int(z["original"])
        assert max(float(z[k]) for k in ("terminal","average"))<=rounding
    comparison=[]
    for src in rows(out/"sources.csv"):
        n=src["bins"]
        assert src["digest"]==file_digest(trial/"constant"/f"bins-{n}/faces.csv")
        subset=[x for x in data if x["bins"]==n]
        assert list(sizes(r,[float(x["h"]) for x in subset]))==[int(x["pieces"]) for x in subset]
        for x in rows(reference/"escape.csv"):
            if x["method"]!="constant" or x["bins"]!=n or x["parts"]!="1":
                continue
            y=subset[2*int(x["step"])-1]
            raw=float(x["raw_erg"])
            assert abs(float(y["raw"])/raw-1)<rounding
            actual=float(y["escaped"])
            lo,hi=float(x["causal_lo"]),float(x["causal_hi"])
            error=max(0.,actual-hi,lo-actual)/raw
            assert error<=rounding
            comparison.append(dict(bins=n,goal=x["goal"],stage=y["stage"],crossings=x["crossings"],
                constant=float(x["surface_erg"])/raw,characteristics=actual/raw,lower=lo/raw,
                upper=hi/raw,outside=error))
    assert len(comparison)==46
    switches=rows(out/"switch.csv")
    assert len(switches)==92
    for x in switches:
        assert max(abs(float(x[k])) for k in ("defect","transport"))<=rounding
        if float(x["native"])==0.:
            assert float(x["escaped"])==0.
    storage=forecast(root,pin,r,data)
    save(out/"comparison.csv",comparison)
    save(out/"storage.csv",storage)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise RuntimeError("Expected RUN PIN REFERENCE TRIAL OUTPUT with assertions")
    with localcontext() as ctx:
        ctx.prec=80
        audit(*map(Path,sys.argv[1:]))
