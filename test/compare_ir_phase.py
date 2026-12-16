"""Separate timing and central thermodynamic differences on a monotone collapse.

Interpolate diagnostics only, never a checkpoint. Use the lower central
density at each common clock, so neither trajectory needs extrapolation.
"""
from bisect import bisect_left
from pathlib import Path
import math
import sys

from check_ir_coupled import clock_after, rows, save


def clock(r):
    return float(r["time"]),float(r["low"])


def compare(coarse, fine, parts):
    assert parts>1 and len(fine)==len(coarse)*parts and len(coarse)>1
    first=int(coarse[0]["step"])
    for records in (coarse,fine):
        for j,r in enumerate(records):
            assert int(r["step"])==first+j and float(r["dt"])>0
            assert 0<float(r["centre_h2"])<=1 and min(float(r[k]) for k in ("centre_rho","centre_T"))>0
            if j:
                prev=records[j-1]
                assert clock_after(clock(prev),float(r["dt"]))==clock(r)
                assert float(prev["centre_rho"])<float(r["centre_rho"])
    coarse_rho,fine_rho=([float(r["centre_rho"]) for r in records] for records in (coarse,fine))
    for j,r in enumerate(coarse):
        block=fine[j*parts:(j+1)*parts]
        assert all(float(x["dt"])==float(r["dt"])/parts for x in block)
        target=block[-1]
        assert clock(r)==clock(target)
        c=coarse_rho[j]
        f=float(target["centre_rho"])
        density=min(c,f)
        sign=1 if c>=f else -1
        axis, rho, reference=(coarse,coarse_rho,target) if sign==1 else (fine,fine_rho,r)
        k=bisect_left(rho,density)
        if k==0:
            continue
        assert k<len(axis)
        a,b=axis[k-1:k+1]
        # Evaluate each difference before adding it to the large clock.
        # The crossing lies in this bracket if density is monotone between
        # samples. The alternatives show interpolation sensitivity only.
        def lag(x):
            t,lo=clock(target)
            u,low=clock(a)
            return sign*math.fsum((t,lo,-u,-low,-x*float(b["dt"])))
        x=(density-rho[k-1])/(rho[k]-rho[k-1])
        y=math.log(density/rho[k-1])/math.log(rho[k]/rho[k-1])
        z=math.expm1(-.5*math.log(density/rho[k-1]))/math.expm1(-.5*math.log(rho[k]/rho[k-1]))
        assert all(0<=u<=1 for u in (x,y,z))
        entry=dict(step=r["step"],trial=target["step"],density=density,
                   rho_relative=(c-f)/f,interpolated="coarse" if sign==1 else "fine",
                   lower=a["step"],upper=b["step"],min_lag_s=min(lag(1.),lag(0.)),
                   max_lag_s=max(lag(1.),lag(0.)),
                   lag_s=lag(y),linear_s=lag(x),inverse_sqrt_s=lag(z))
        for key,label in (("centre_T","T_K"),("centre_h2","h2")):
            left,right,ref=(float(row[key]) for row in (a,b,reference))
            entry[label+"_clock"]=float(r[key])-float(target[key])
            entry[label+"_density"]=sign*(left-ref+y*(right-left))
            entry[label+"_sensitivity"]=max(abs(y-x),abs(y-z))*abs(right-left)
        yield entry


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected COARSE_STATES FINE_STATES PARTS NEW_CSV")
    base,fine=(rows(Path(p)) for p in sys.argv[1:3])
    parts=int(sys.argv[3])
    n,= [j for j,r in enumerate(base) if r["step"]==fine[0]["step"]]
    result=list(compare(base[n:],fine,parts))
    dest=Path(sys.argv[4])
    assert result and not dest.exists()
    save(dest,result)
