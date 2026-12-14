"""Compare temporal refinements at the same measured mass coordinates.

python3 -B scripts/refinement_abn02.py RUN REFINEMENT_DIR > vertices.csv
Read closed refinements of a complete coupled step, with the original
run as the one-bin control. No reference temperature enters the solve.
"""
import csv
from pathlib import Path
import subprocess
import sys

from abn02_compare import compare, interpolate, profiles
from compare_cloud_forces import snapshot
from compare_cloud_states import read
from refinement_cost import cost


def measurements(root,out):
    schedule=list(cost(root,out))
    step, = {s["step"] for s in schedule}
    base=snapshot(root,step)
    reference=root/"ck"/f"ck_{step:09d}.h5"
    subprocess.run(["h5diff","-q",reference,out/"bins-1.h5"],check=True)
    config,clock,original=read(reference,precise=True)
    observed={}
    for r in compare(root,step,"red"):
        key=r["curve"]
        if key in ("T_M","fH2_M","vr_M") and (key not in observed or r["x"]<observed[key]["x"]):
            observed[key]=r
    if len(observed)!=3:
        raise ValueError("Incomplete ABN02 curves")
    previous={}
    for item in schedule:
        n=item["bins"]
        cfg,t,state=read(out/f"bins-{n}.h5",precise=True)
        if cfg!=config or t!=clock or state["r"]!=original["r"]:
            raise ValueError("Different solver configuration, clock or radii")
        grid=profiles(base._replace(state=state))
        for curve,r in observed.items():
            value=interpolate(*grid[curve],r["x"])
            if value is None or (n==1 and value!=r["titan"]):
                raise ValueError("Missing coverage or changed control")
            answer,target=value,r["abn02"]
            if curve!="vr_M":
                answer,target=10.**answer,10.**target
            delta=answer-previous[curve] if curve in previous else None
            previous[curve]=answer
            yield dict(step=step,bins=n,accepted=item["accepted"],time_s=t[0],time_lo_s=t[1],
                       curve=curve,mass_msun=10.**r["x"],red=target,titan=answer,
                       difference=answer-target,change=delta)


if __name__=="__main__":
    data=list(measurements(*map(Path,sys.argv[1:])))
    out=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
