"""Separate material response from explicit absorption in the 1144 replay."""
from fractions import Fraction as F
from math import isfinite, ulp
from pathlib import Path
import sys

from check_hot_exchange_span import C
from check_radiation_trace import NG
from compare_projection_window import records, save


def mean(r):
    hi,lo=F(r["hi"]),F(r["lo"])
    if r["theta"]==1:
        assert r["mean"]==hi
        return hi+lo
    assert r["theta"]==0.5 and r["mean"]==float((hi+F(r["prior"]))/2)
    return (hi+lo+F(r["prior"])+F(r["prior_lo"]))/2


def arithmetic(r):
    return F(r["specific"])-(C*F(r["kap"])*mean(r)-F(r["emiss"]))


def separate(folder):
    saved={}
    for row in records(folder/"exchange.csv"):
        if row["combined"]=="true":
            key=float(row["theta"]),int(row["k"]),int(row["g"])
            assert key not in saved and row["step"]=="1144"
            saved[key]={k:float(v) for k,v in row.items() if k not in ("masked","combined")}
    samples={}
    for row in records(folder/"material.csv"):
        key=float(row["theta"]),int(row["k"]),int(row["g"])
        r={k:float(v) for k,v in row.items()}
        assert all(map(isfinite,r.values())) and r["step"]==1144
        assert key in saved and r["band"] not in samples.setdefault(key,{})
        samples[key][r["band"]]=r
    assert samples.keys()==saved.keys() and saved
    for key,s in saved.items():
        theta,k,g=key
        cases=samples[key]
        assert set(cases)==set(range(NG+2))
        a=cases[0]
        assert (a["hi"],a["kap"],a["power"])==(s["energy"],s["kap"],s["power"])
        assert cases[NG+1]["power"]==s["post"]
        dm=F(s["dm"])
        volume=F(s["volume"])
        for band in range(1,NG+2):
            b=cases[band]
            assert (a["prior"],a["prior_lo"])==(b["prior"],b["prior_lo"])
            delta=mean(b)-mean(a)
            # Match the reported subtraction order. The attribution below
            # uses exact differences of both stored words throughout.
            reported=(b["hi"]-a["hi"])+(b["lo"]-a["lo"])
            assert reported==(s["shift"] if band in (g,NG+1) else 0.)
            if band not in (g,NG+1):
                assert (a["hi"],a["lo"])==(b["hi"],b["lo"])
            # The coefficient increment acts on the new energy so the
            # cross term is included exactly once. All powers are erg/s.
            explicit=C*dm*F(a["kap"])*delta
            opacity=C*dm*(F(b["kap"])-F(a["kap"]))*mean(b)
            emission=-dm*(F(b["emiss"])-F(a["emiss"]))
            line=-volume*(F(b["line"])-F(a["line"]))
            rounding=dm*(arithmetic(b)-arithmetic(a))
            storage=delta*volume/(F(theta)*F(s["dt"]))
            observed=F(b["power"])-F(a["power"])
            other=observed-explicit-opacity-emission-line-rounding-storage
            yield dict(theta=theta,k=k,g=g,band=band,before=a["power"],after=b["power"],
                       step_ulp=float(delta/F(theta)/F(ulp(a["hi"]))),
                       mean_ulp=(b["mean"]-a["mean"])/ulp(a["mean"]),
                       kap_ulp=(b["kap"]-a["kap"])/ulp(a["kap"]),
                       emiss_ulp=(b["emiss"]-a["emiss"])/ulp(a["emiss"]),
                       explicit=float(explicit),opacity=float(opacity),emission=float(emission),
                       line=float(line),storage=float(storage),rounding=float(rounding),
                       other=float(other),oracle_error=float(dm*abs(arithmetic(b))))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this verification")
    save(Path(sys.argv[2]),separate(Path(sys.argv[1])))
