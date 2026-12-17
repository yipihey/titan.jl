"""Refine the full step 151 proposal without overwriting either endpoint."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_later_cloud_steps import measure, proposed, read, require
from compare_cloud_states import compare


def interval(root,run,count):
    start = "ck/ck_000000150.h5"
    for group in ("/state","/meta"):
        subprocess.run(["h5diff","-q",root/start,run/start,group,group],check=True)
    cfg = tomllib.loads((root/"config.toml").read_text())
    require(cfg["solver"]["precond_lw"],"Missing angular correction")
    for filename in ("config.toml","boundary.toml"):
        require((root/filename).read_bytes()==(run/filename).read_bytes(),"Different "+filename)
    indices = list(range(151,151+count))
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


def checks(root,runs):
    base = root/"3-free-151"
    coarser = {}
    for i,count in enumerate((1,2,4,8)):
        folder = runs/f"{i}-split-151-{count}" if i else base
        record = interval(base,folder,count)
        end = folder/f"ck/ck_{150+count:09d}.h5"
        for parts in ([4,1] if count==8 else [count//2] if i else []):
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
    audit = repeat if sys.argv[1:2]==["--repeat"] else checks
    records = list(audit(*map(Path,sys.argv[2:] if audit==repeat else sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
