"""Validate and integrate raw central radiation residuals from accepted stages.

python3 -B scripts/cloud_radiation.py RUN radiation.csv > balance.csv
Use --trial RUN DIR/trial.csv only for independent advances from original inputs.
Storage, loss and residual are in erg cm^-2 s^-1. Positive loss drains the shell.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cloud_acoustics import fixed_steps
from cloud_prefix import clock, file_digest, pinned_provenance
from compare_cloud_states import read, shell_volume

GAMMA = 2-math.sqrt(2)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
C = (1-GAMMA)/(2-GAMMA)


def extrapolate(before,lo,mid,tail):
    """Fixed-volume BDF extrapolation, retaining each two-sum remainder."""
    delta=mid-before
    rem=math.fsum((mid,-before,-delta))
    high=mid+B*delta
    err=math.fsum((mid,B*delta,-high))
    low=tail+err+B*(rem+(tail-lo))
    return high+low,math.fsum((high,low,-(high+low)))


def balance(tr, end, before, after, dt, area, volume, *, tails=None):
    start = before*volume
    mid = tr["E"]*volume
    if end["E"] != after:
        raise ValueError("Wrong group endpoint")
    if tails is not None:
        initial,final=tails
        if end.get("energy_tail")!=final or "energy_tail" not in tr:
            raise ValueError("Missing or mismatched radiation remainder")
        history=extrapolate(before,initial,tr["E"],tr["energy_tail"])
    for r, old, h in ((tr,start,GAMMA*dt),(end,mid+B*(mid-start),C*dt)):
        if tails is not None:
            prior,low=(before,initial) if r is tr else history
            old=prior*volume
        if not all(map(math.isfinite,r.values())) or r["E"] < 0:
            raise ValueError("Invalid stage")
        if (r["old_erg"],r["area_cm2"],r["volume_cm3"],r["stage_s"]) != (old,area,volume,h):
            raise ValueError("Different geometry or history")
        if tails is None:
            storage = (r["E"]*volume-old)/h/area
        else:
            tail=r["energy_tail"]
            if r["E"]+tail!=r["E"]:
                raise ValueError("Invalid stage remainder")
            storage = ((r["E"]-prior)+(tail-low))*volume/h/area
        if storage != r["storage"] or r["residual"]-storage != r["loss"]:
            raise ValueError("Inconsistent stage budget")
    def mean(key):
        return GAMMA*(1+B)*tr[key] + C*end[key]
    measured = (start-after*volume)/dt/area
    if tails is not None:
        measured=math.fsum((before,-after,initial,-final))*volume/dt/area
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


def trial_endpoint(root, directory, step, time, dt, grid):
    path = directory / f"trial_{step:09d}.h5"
    config, t, state = read(path)
    reference, _, _ = read(root/"ck"/f"ck_{step:09d}.h5")
    if (clock(path) != (step,time,dt) or t != time or config != reference
            or state["r"] != grid):
        raise ValueError("Unmatched trial endpoint")
    return state


def check(root, path, *, details=False, trial=False):
    prior = 0
    with path.open() as file:
        for k,block in groupby(csv.DictReader(file),lambda r:int(r["step"])):
            if k <= prior:
                raise ValueError("Steps must increase")
            prior = k
            [(step,_,time,dt,a,b,_)] = fixed_steps(root,k,k)
            if trial:
                b = trial_endpoint(root,path.parent,step,time,dt,a["r"])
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
                    if row.pop("independent_trial",None) != ("true" if trial else None):
                        raise ValueError("Trial and replay records cannot be interchanged")
                    if row.pop("point")!=point or row.pop("last_mask")!=mask:
                        raise ValueError("Inconsistent stage identifier")
                    row.update((name,float(v)) for name,v in row.items())
                    if (row["group"],row["time_s"],row["dt_s"],row["initial_E"]) != (g,time,dt,before):
                        raise ValueError("Different reference state")
                tails=None
                if "radiation_lo" in b:
                    tails=(a["radiation_lo"][g-1],b["radiation_lo"][g-1])
                elif g==1 and "ir_lo" in b and "energy_tail" in tr:
                    tails=(a["ir_lo"][0],b["ir_lo"][0])
                result = balance(tr,end,before,after,dt,area,volume,tails=tails)
                summary = dict(step=step,group=g,dt_s=dt,initial_E=before,stage_E=tr["E"],
                               final_E=after,last_mask=mask,**result)
                if trial:
                    summary["independent_trial"] = "true"
                if details:
                    if tr["err_est"] != end["err_est"]:
                        raise ValueError("Different error estimates in one step")
                    total = math.fsum(b[f"E_{j}"][0] for j in range(1,ng+1))*volume
                    summary.update(time_s=time,mid_residual=tr["residual"],end_residual=end["residual"],
                                   final_total_erg=total,err_est=end["err_est"])
                yield summary
    if not prior:
        raise ValueError("Empty radiation record")


def replay(root, manifest, path):
    """Read selected stage data once, checking against the pinned physical lineage."""
    # Only generated names can select local files. Never use a supplied path
    # from the manifest or export unrecognized columns of the stage CSV.
    source = file_digest(path)
    rows = list(check(root,path,details=True))
    if file_digest(path) != source:
        raise ValueError("Replay changed during read")
    steps = {k for r in rows for k in (r["step"]-1,r["step"])}
    provenance = pinned_provenance(root,manifest,steps)
    return dict(provenance=provenance,sha256=source,rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trial",action="store_true")
    parser.add_argument("run",type=Path)
    parser.add_argument("stages",type=Path)
    args = parser.parse_args()
    rows = list(check(args.run,args.stages,trial=args.trial))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
