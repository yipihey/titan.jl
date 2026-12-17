"""Independent exchange arithmetic on pinned, rounded material coefficients."""
import csv
from fractions import Fraction as F
from itertools import groupby
import math
from pathlib import Path
import sys

from check_native_cloud_lw import read,require

C=29979245800


def exact(row,mean):
    dm,kappa,emission,line,volume=(F(row[k]) for k in ("dm","opacity","emiss","loss","volume"))
    return (C*kappa*mean-emission)*dm-line*volume


def budget(rows):
    # Charge only the exchange rounding defect. The remaining terms
    # in each saved equation (including transport) are held fixed.
    a=rows[0]
    gas=F(a["temperature"])-sum(F(r["residual"]) for r in rows)
    rounded=continuous=gas
    for r in rows:
        theta=F(r["theta"])
        mean=theta*F(r["energy"])+(1-theta)*F(r["prior"])
        require(r["mean"]==float(mean),"Unexpected stage mean")
        exchange=(C*r["opacity"]*r["mean"]-r["emiss"])*r["dm"]-r["loss"]*r["volume"]
        require(r["exchange"]==exchange,"Different exchange")
        rounded+=F(exchange)-exact(r,F(r["mean"]))
        continuous+=F(exchange)-exact(r,mean)
    scale=F(a["dt"])/F(a["acoustic"])/F(a["tol"])
    return dict(native=float(F(a["gas"])*scale),sum_only=float(gas*scale),
                exchange=float(rounded*scale),midpoint=float(continuous*scale))


def step(value,shift):
    for _ in range(abs(shift)):
        value=math.nextafter(value,math.inf if shift>0 else -math.inf)
    return value


def audit(pin,terms):
    base={(int(r["call"]),int(r["k"])):r for r in read(pin/"gates.csv")
          if r["phase"]=="after" and r["combined"]=="true"}
    saved={}
    expected={(1,g,h) for g in range(1,7) for h in (-2,-1,1,2)}
    key=lambda r:tuple(int(r[k]) for k in ("call","band","shift","k"))
    for (call,band,shift,k),block in groupby(read(terms),key=key):
        anchor=base[call,k]
        group=[{name:float(v) for name,v in row.items()} for row in block]
        require([r["g"] for r in group]==list(range(1,7)),"Missing radiation group")
        for g,r in enumerate(group,1):
            require(all(math.isfinite(v) for v in r.values()) and
                    all(r[name]==float(anchor[name]) for name in ("dt","theta","acoustic")) and
                    r["energy"]==step(float(anchor[f"E{g}"]),shift if g==band else 0),
                    "Wrong energy, scale or timing")
            if not band:
                require(not shift and r["residual"]==float(anchor[f"row{g}"]) and
                        all(r[name]==float(anchor[name]) for name in ("temperature","gas")),
                        "Different baseline")
            r["tol"]=float(anchor["tol"])
        a=group[0]
        gas=0.
        for r in group:
            gas+=r["residual"]
        require(a["temperature"]-gas==a["gas"],"Incorrect gas residual")
        metrics=budget(group)
        if band:
            require((k,band,shift) in expected and call==1,"Unexpected probe")
            expected.remove((k,band,shift))
        else:
            require((call,k) not in saved,"Repeated state")
            saved[call,k]=group
        row=group[band-1] if band else a
        ref=saved[call,k][band-1] if band else a
        leverage=(C*ref["opacity"]*ref["theta"]*ref["dm"]*math.ulp(ref["energy"])*
                  ref["dt"]/ref["acoustic"]/ref["tol"])
        yield dict(call=call,k=k,band=band,shift=shift,**metrics,
                   same_mean=row["mean"]==ref["mean"],same_opacity=row["opacity"]==ref["opacity"],
                   same_emission=row["emiss"]==ref["emiss"],one_spacing=leverage if band else None)
    require(not expected and saved.keys()==base.keys(),"Incomplete trial series")


if __name__=="__main__":
    results=list(audit(*map(Path,sys.argv[1:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
