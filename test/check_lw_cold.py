"""Verify copied stage solves against the archived cold step and its subdivisions."""
import csv
import math
from pathlib import Path
import sys

from check_later_cloud_steps import read, require
from compare_cloud_states import checkpoint_config, read as checkpoint
from lw_budget import band


def audit(reference, probes):
    solve = 0
    prior = None
    for parts, label in enumerate(("free-77","split-77-2","split-77-4","split-77-8"),1):
        name = f"{parts}-{label}"
        base, trial = reference/name, probes/name
        steps = read(base/"solver.csv")
        blocks = read(trial/"block.csv")
        shells = read(trial/"shells.csv")
        count = 2**(parts-1)
        require(len(steps)==count,"Wrong subdivision")
        for step, event in enumerate(steps,77):
            require(int(event["step"])==step and event["mode"]=="trbdf2","Wrong stage history")
            header,_,state = checkpoint(base/f"ck/ck_{step:09d}.h5",precise=True)
            group,factor = band(checkpoint_config(header)["radiation"]["edges_ev"])
            require(group==3,"Unexpected LW band")
            n = len(state["E_3"])
            for theta in (0.5,1.):
                solve += 1
                rows = [r for r in blocks if int(r["solve"])==solve]
                require(rows and all(float(r["theta"])==theta and int(r["step"])==step
                        and int(r["iter"])==j and r["start"]=="recorded"
                        and int(r["thin"])==n-1 and r["lagged"]=="Val{:response}()"
                        for j,r in enumerate(rows)),"Incomplete stage trace")
                require(all(r["status"]=="update" for r in rows[:-1]) and
                        rows[-1]["status"] in ("resolved","infeasible_direction","budget"),
                        "Missing stop")
                by_shell = [r for r in shells if int(r["solve"])==solve]
                require(len(by_shell)==n*len(rows),"Unexpected number of shells")
                for j in range(len(rows)):
                    chunk = by_shell[j*n:(j+1)*n]
                    require(len(chunk)==n and all(int(r["step"])==step and int(r["iter"])==j
                            and int(r["k"])==k for k,r in enumerate(chunk,1)),"Shell order")
                    require(all(0<float(r["E"])<math.inf for r in chunk) and
                            sum(float(r["trial_E"])<=0 for r in chunk)==int(rows[j]["negative"]),
                            "Incorrect feasibility record")
                    if j:
                        require(all(float(a["trial_"+q])==float(b[q])
                                for a,b in zip(previous,chunk) for q in ("E","F")),"Broken update")
                    previous = chunk
                energies = [float(r["E"]) for r in by_shell[:n]]
                if theta==1.:
                    require(energies==list(state["E_3"]) and
                            [float(r["F"]) for r in by_shell[:n]]==list(state["F_3"][1:]),
                            "Different accepted LW solution")
                peak = max(energies)
                require(0<min(energies)<=peak<math.inf,"Invalid energy")
                def difference(left,right):
                    return max(abs(a-b) for a,b in zip(left,right,strict=True))
                trial_E = [float(r["trial_E"]) for r in by_shell[:n]]
                final = [float(r["E"]) for r in chunk]
                first, last = rows[0], rows[-1]
                before = after = None
                if theta==1. and step==76+count:
                    if prior is not None:
                        before = difference(prior[0],energies)/peak
                        if prior[2]==last["status"]=="resolved":
                            after = difference(prior[1],final)/max(final)
                    prior = energies,final,last["status"]
                resolved = last["status"]=="resolved"
                yield dict(parts=count,step=step,theta=theta,status=last["status"],
                           applied=len(rows)-1,peak=peak,thin=first["thin"],failures=first["failures"],
                           gap=first["gap"],delta=first["delta"],first_dE_peak=difference(trial_E,energies)/peak,
                           negative=first["negative"],end_gap=last["gap"],end_delta=last["delta"],
                           dE_peak=difference(final,energies)/peak if resolved else None,
                           gas_change=last["gas_change"] if resolved else None,
                           exposure=peak*factor*float(event["dt_s"]),
                           change_exposure=difference(final,energies)*factor*float(event["dt_s"]) if resolved else None,
                           before=before,after=after)
        require(len(shells)==n*len(blocks) and len({r["solve"] for r in blocks})==2*count,
                "Extra probe records")


if __name__=="__main__":
    result = list(audit(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
