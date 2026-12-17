"""Compare time subdivisions of the same saved proposal and initial state."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_later_cloud_steps import measure, proposed, read, require
from compare_cloud_states import compare


def interval(root,run,count,step=151):
    start = f"ck/ck_{step-1:09d}.h5"
    for group in ("/state","/meta"):
        subprocess.run(["h5diff","-q",root/start,run/start,group,group],check=True)
    cfg = tomllib.loads((root/"config.toml").read_text())
    require(cfg["solver"]["precond_lw"],"Missing angular correction")
    for filename in ("config.toml","boundary.toml"):
        require((root/filename).read_bytes()==(run/filename).read_bytes(),"Different "+filename)
    indices = list(range(step,step+count))
    require([int(r["step"]) for r in read(run/"solver.csv")]==indices,"Wrong interval length")
    steps = [measure(run,n,cfg)[2] for n in indices]
    duration = proposed(root/start)
    require(all(s["dt_s"]==duration/count and not s["retries"] for s in steps),
            "Unequal substeps")
    ledger = read(run/"conservation.csv")
    require([int(r["step"]) for r in ledger]==indices,"Incomplete conservation history")
    def total(key):
        return math.fsum(float(r[key]) for r in ledger)
    return dict(parts=count,dt_s=duration/count,gmres=sum(s["gmres"] for s in steps),
                newton=sum(s["newton"] for s in steps),max_error=max(float(s["error"]) for s in steps),
                coupling=max(s["coupling"] for s in steps),escaped=total("h2_escaped_erg"),
                imbalance=abs(total("imbalance")/total("flux_work")),
                max_unshielded_sum=math.fsum(s["lw_exposure"] for s in steps))


def repeat(root,runs):
    """The first quarter step repeats the capped step in another process."""
    left,right = root/"2-151",runs/"2-split-151-4"
    name = "ck/ck_000000151.h5"
    for group in ("/meta","/state/ir_history"):
        subprocess.run(["h5diff","-q",left/name,right/name,group,group],check=True)
    for table in ("solver","conservation","h2_stages","radiation_budget","radiation_midpoints"):
        def records(folder):
            return [{k:v for k,v in row.items() if k!="wall_s"} for row in
                    read(folder/(table+".csv")) if row["step"]=="151"]
        a,b = records(left),records(right)
        if table=="radiation_budget":
            for k in ("signed_erg","absolute_erg"):
                x,y = float(a[0].pop(k)),float(b[0].pop(k))
                yield dict(field=k,max_abs=abs(x-y),relative_sup=abs((x-y)/x))
        require(a and a==b,"Repeat differs in "+table)
    for row in compare(left/name,right/name):
        if row["changed"] and row["field"] not in ("E","F","ir_lo"):
            require(row["field"].startswith(("E_","F_")),"Changed material state")
            yield {k:row[k] for k in ("field","max_abs","relative_sup")}


def checks(root,runs,step=None):
    # The first archive stores the full proposal in a separate experiment.
    # New sequences include the full step ahead of its own subdivisions.
    if step is None:
        step,base,offset = 151,root/"3-free-151",0
    else:
        base,offset = runs/f"1-free-{step}",1
        start = f"ck/ck_{step-1:09d}.h5"
        for group in ("/state","/meta"):
            subprocess.run(["h5diff","-q",root/start,base/start,group,group],check=True)
        require((root/"boundary.toml").read_bytes()==(base/"boundary.toml").read_bytes(),
                "Different boundary conditions")
        name = f"ck/ck_{step:09d}.h5"
        # Includes both clock components. Only the preconditioner may change.
        list(compare(root/name,base/name,precond_lw=True))
    coarser = {}
    for i,count in enumerate((1,2,4,8)):
        folder = runs/f"{i+offset}-split-{step}-{count}" if i else base
        record = interval(base,folder,count,step)
        end = folder/f"ck/ck_{step-1+count:09d}.h5"
        comparisons = {1:(), 2:(1,), 4:(2,), 8:(4,1)}
        for parts in comparisons[count]:
            previous,last = coarser[parts]
            # compare() requires equal configuration, grid and both clock parts.
            gaps = {r["field"]:r for r in compare(end,previous)}
            yield dict(**record,coarser_parts=parts,T_K=gaps["T"]["max_abs"],
                       T_rel=gaps["T"]["max_fractional"],rho_rel=gaps["rho"]["max_fractional"],
                       x_H2=gaps["x_chem_2"]["max_abs"],lw_rel=gaps["E_3"]["relative_sup"],
                       ir_rel=gaps["E_1"]["relative_sup"],u_cms=gaps["u"]["max_abs"],
                       h2_loss_rel=abs(last["escaped"]-record["escaped"])/abs(record["escaped"]))
        coarser[count] = end,record


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--repeat",action="store_true")
    mode.add_argument("--step",type=int,help="Saved proposal replayed in the same sequence as the subdivisions")
    parser.add_argument("root",type=Path)
    parser.add_argument("runs",type=Path)
    args = parser.parse_args()
    records = list(repeat(args.root,args.runs) if args.repeat else checks(args.root,args.runs,args.step))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
