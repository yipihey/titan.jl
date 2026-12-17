"""Compare native LW acceleration with the instrumented fixed-duration trials."""
from pathlib import Path
import csv
import math
import subprocess
import sys
import tomllib

from check_native_cloud_lw import read, require
from compare_cloud_states import checkpoint_config, differences, read as checkpoint


def state_gaps(left,right,clock):
    """Report peak-normalized differences for each affected radiation field."""
    require(left.keys()==right.keys(),"Different state schema")
    require(left["m"][1:]==right["m"][1:],"Changed enclosed mass at positive radius")
    require(left["r"][0]==right["r"][0]==0,"Origin moved")
    for state in (left,right):
        require(state["m"][1]-state["m"][0]==state["m"][1],
                "Inner mass changes the mass of the first shell")
    # The first mass is a solved boundary equation. Report the absolute
    # difference in grams. Its physical reference value is zero.
    gaps = {"origin_g":abs(left["m"][0]-right["m"][0])}
    for key,values in left.items():
        if key in ("E","F","ir_lo","m"):
            continue  # group columns and compensated IR energy below
        if key in ("E_1","E_3","F_3","F_5","F_6"):
            low = (left["ir_lo"],right["ir_lo"]) if key=="E_1" else None
            delta = differences(clock,key,values,right[key],low)
            require(delta["relative_sup"] is not None,"Zero scale for "+key)
            gaps[key] = delta["relative_sup"]
        else:
            require(values==right[key],"Changed "+key)
    return gaps


def budget_gaps(ref,trial):
    a, = read(ref/"radiation_budget.csv")
    b, = read(trial/"radiation_budget.csv")
    require(a.keys()==b.keys(),"Changed radiation budget schema")
    gaps = {}
    for k in a:
        if k in ("signed_erg","absolute_erg"):
            gaps[k+"_rel"] = abs((float(b[k])-float(a[k]))/float(a[k]))
        else:
            require(a[k]==b[k],"Changed radiation budget "+k)
    return gaps


def check(suite,matched,run):
    cfg = tomllib.loads((suite/"config.toml").read_text())
    require("precond_lw" not in cfg["solver"],"Unexpected reference preconditioner")
    cfg["solver"]["precond_lw"] = True
    for i,n in enumerate((109,108,114,109),1):
        ref = matched/("warmup" if i==1 else str(n))/"reuse"
        d = run/f"{i}-{n}"
        require(tomllib.loads((d/"config.toml").read_text())==cfg,"Changed physical input")
        require((suite/"boundary.toml").read_bytes()==(d/"boundary.toml").read_bytes(),
                "Changed boundary conditions")
        c, = read(d/"solver.csv")
        r, = read(ref/"solver.csv")
        require(all(c[k]==r[k] for k in ("step","time_s","time_lo_s","dt_s","mode")),
                "Different interval")
        for k in (n-1,n):
            name = f"ck/ck_{k:09d}.h5"
            header,clock,trial = checkpoint(d/name,precise=True)
            require(checkpoint_config(header)==cfg,"Changed checkpoint configuration")
            _,when,reference = checkpoint(ref/name,precise=True)
            require(clock==when,"Different time")
            # Compare all initial arrays and the outgoing ray history exactly.
            group = "/state" if k<n else "/state/ir_history"
            subprocess.run(["h5diff","-q",ref/name,d/name,group,group],check=True)
        gaps = state_gaps(reference,trial,clock[0]) | budget_gaps(ref,d)
        require(all(math.isfinite(v) for v in gaps.values()),"Invalid comparison")
        for table in ("conservation","h2_stages","radiation_midpoints"):
            name = table+".csv"
            require(read(ref/name)==read(d/name),"Changed "+table)
        require({k:v for k,v in c.items() if k!="wall_s"}==
                {k:v for k,v in r.items() if k!="wall_s"},"Unexpected work difference")
        if i==4:
            name = "ck/ck_000000109.h5"
            subprocess.run(["h5diff","-q",run/"1-109"/name,d/name],check=True)
        status = tomllib.loads((d/"status.toml").read_text())
        yield dict(sample=d.name,step=n,gmres=c["gmres"],newton=c["newton"],
                   dt=c["dt_s"],wall_s=c["wall_s"],peak_rss=status["process_peak_rss_bytes"],**gaps)


if __name__=="__main__":
    rows = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
