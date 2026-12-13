"""Validate and integrate raw central radiation residuals from accepted stages.

python3 -B test/check_cloud_radiation.py RUN radiation.csv > balance.csv
Storage, loss and residual are in erg cm^-2 s^-1. Positive loss drains the shell.
"""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_acoustics import fixed_steps
from compare_cloud_states import shell_volume

GAMMA = 2-math.sqrt(2)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
C = (1-GAMMA)/(2-GAMMA)


def balance(tr, end, before, after, dt, area, volume):
    start = before*volume
    mid = tr["E"]*volume
    if end["E"] != after:
        raise ValueError("Wrong group endpoint")
    for r, old, h in ((tr,start,GAMMA*dt),(end,mid+B*(mid-start),C*dt)):
        if not all(map(math.isfinite,r.values())) or r["E"] < 0:
            raise ValueError("Invalid stage")
        if (r["old_erg"],r["area_cm2"],r["volume_cm3"],r["stage_s"]) != (old,area,volume,h):
            raise ValueError("Different geometry or history")
        storage = (r["E"]*volume-old)/h/area
        if storage != r["storage"] or r["residual"]-storage != r["loss"]:
            raise ValueError("Inconsistent stage budget")
    def mean(key):
        return GAMMA*(1+B)*tr[key] + C*end[key]
    measured = (start-after*volume)/dt/area
    loss, residual = mean("loss"), mean("residual")
    # Propagate the rounding in the extrapolated energy history as an
    # absolute flux. Near steady state the change itself can be exactly zero.
    scale = math.fsum([abs(start),abs(mid),abs(after*volume)])/dt/area
    scale += math.fsum(mean_abs for r in (tr,end)
                       for mean_abs in (abs(r["storage"]),abs(r["loss"]),abs(r["residual"])))
    gap = math.fsum((loss,-measured,-residual))
    # One spacing per multiply, addition or division in the history,
    # two storage quotients, two quadratures and the final difference.
    if abs(gap) > 24*math.ulp(scale):
        raise ValueError("Inconsistent integrated budget")
    return dict(measured=measured,loss=loss,residual=residual,
                residual_erg=residual*area*dt,accounting_error=gap)


def check(root, path):
    prior = 0
    with path.open() as file:
        for k,block in groupby(csv.DictReader(file),lambda r:int(r["step"])):
            if k <= prior:
                raise ValueError("Steps must increase")
            prior = k
            [(step,_,time,dt,a,b,_)] = fixed_steps(root,k,k)
            radius = b["r"][1]
            area,volume = 4*math.pi*radius*radius,shell_volume(0,radius)
            ng = sum(key.startswith("E_") for key in b)
            rows = list(block)
            if not ng or len(rows)!=2*ng:
                raise ValueError("Incomplete stages")
            for g in range(1,ng+1):
                key = f"E_{g}"
                before,after = a[key][0],b[key][0]
                tr,end = rows[g-1],rows[ng+g-1]
                mask = tr["last_mask"]
                if mask not in ("true","false"):
                    raise ValueError("Invalid last mask")
                for row,point in ((tr,"midpoint"),(end,"endpoint")):
                    if row.pop("point")!=point or row.pop("last_mask")!=mask:
                        raise ValueError("Inconsistent stage identifier")
                    row.update((name,float(v)) for name,v in row.items())
                    if (row["group"],row["time_s"],row["dt_s"],row["initial_E"]) != (g,time,dt,before):
                        raise ValueError("Different reference state")
                result = balance(tr,end,before,after,dt,area,volume)
                yield dict(step=step,group=g,dt_s=dt,initial_E=before,stage_E=tr["E"],
                           final_E=after,last_mask=mask,**result)
    if not prior:
        raise ValueError("Empty radiation record")


if __name__ == "__main__":
    rows = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
