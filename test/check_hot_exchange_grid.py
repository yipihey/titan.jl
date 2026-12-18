"""Measure IR sensitivity on the shared clocks of nested Run 98 replays."""
from pathlib import Path
import sys

from check_compensated_exchange import interval, radiation
from check_growth_window import trajectory
from check_thermal_grid import lw_history, profiles
from cloud_prefix import clock_after
from cloud_boundary_work import records
from cloud_retry_cost import GAMMA, C2
from cloud_spectrum import check, checkpoint
from compare_cloud_states import checkpoint_config, read, verify_same_start
from compare_projection_window import save, summary
from refinement_cost import remaining, stamp


def check_calls(folder,solver,steps,stats):
    calls = list(records(folder/"calls.csv"))
    # With secant iteration, every successful stage has one
    # initial transfer plus one per post-gas correction attempt.
    check(solver["h2_iteration"]=="secant" and
          stats["rejected_newton"]==stats["rejected_error"]==0,
          "Need a trace of rejected or predicted stages")
    check(len(calls)==stats["transfers"]+stats["reuses"]-2*len(steps) and all(
        0<=float(r["change"])<=solver["newton_tol"] and
        r["outcome"] in ("taken","failed","mode","unchanged") and
        (float(r["change"])>0)==(r["outcome"] in ("taken","failed"))
        for r in calls),"Invalid correction log")
    i = 0
    for step in steps:
        before = i
        for theta,factor in ((0.5,GAMMA),(1.,C2)):
            j = i
            while i<len(calls) and float(calls[i]["θ"])==theta:
                check(float(calls[i]["dt"])==factor*float(step["dt_s"]),"Wrong stage clock")
                i += 1
            check(i>j,"Missing correction stage")
        check(i-before+2==int(step["transfers"])+int(step["reuses"]),"Wrong transfer count")
    check(i==len(calls),"Trailing stage")
    stats.update(calls=len(calls),taken=sum(r["outcome"]=="taken" for r in calls),
                 failed=sum(r["outcome"]=="failed" for r in calls))


def report(data,out,*,polish=False,retry=None,fine=False):
    if fine:
        check(retry==855 and polish,"Fine corrections are available from step 855")
    if retry is None:
        anchor,window = 706,(700,709,706)
        root,base_dir = data/"cloud",data/"late"
        trial_dir = data/"polish" if polish else base_dir
        start = base_dir/"initial.h5"
        verify_same_start(checkpoint(root,anchor),start,compensated_exchange=True)
    else:
        check(polish,"The later retry archive contains correction trials")
        anchor,window = retry,(852,860,retry)
        root = data/"retry-input"
        case = data/"retries"/str(anchor)
        base_dir,trial_dir = case/"storage",data/f"closure-{anchor}"
        start = base_dir/"initial.h5"
        upgraded = case/"exchange"/"initial.h5"
        verify_same_start(checkpoint(root,anchor),upgraded,compensated_exchange=True)
        verify_same_start(upgraded,start,compensated_density=True)
    levels = (1,2,4,8,16) if fine else (1,2,4) if polish else (1,2,4,8)
    folders = {n:(data/f"fine-{n}" if fine and n>4 else trial_dir)/str(n) for n in levels}
    grid_report(root,window,start,folders,out,base_dir=base_dir if polish else None,retry=retry)


def grid_report(root,window,start,folders,out,*,base_dir=None,retry=None):
    """Compare consecutive factor-of-two grids at their shared two-part clocks."""
    anchor = window[2]
    prev,original,dt = interval(root,window)
    config,epoch,initial = read(start,precise=True)
    solver = checkpoint_config(config)["solver"]
    check(epoch==stamp(prev,"time"),"Invalid starting clock")
    out.mkdir()
    work,budgets,doses,faces,gaps = [],[],[],[],[]
    previous = {}
    for m,(n,folder) in enumerate(folders.items()):
        check(n==2**m,"Missing grid level")
        grid = [clock_after(epoch,dt*(i/n)) for i in range(1,n+1)]
        name = str(n)
        steps,end = trajectory(root,folder,anchor,prev,original,targets=grid,anchor=start)
        stats = summary(name,steps)
        del stats["wall_s"]
        if base_dir is not None:
            check_calls(folder,solver,steps,stats)
            # The two later retries have direct reference runs only
            # at one and two steps. Quarters refine the corrected pair.
            if retry is None or n<=2:
                base = base_dir/name
                baseline_steps = list(records(base/"sequence.csv"))
                check([stamp(s,"time") for s in steps]==[stamp(s,"time") for s in baseline_steps]==grid,
                      "Need matched accepted clocks")
                baseline = base/f"trial-{anchor+n}.h5"
                for row in profiles(baseline,end):
                    gaps.append(dict(coarse=n,fine=n,elapsed_s=dt,**row))
        durations = [float(row["dt_s"]) for row in steps]
        check(stats["duration_s"]==dt and min(durations)>0,"Wrong interval")
        work.append(dict(stats,min_dt=min(durations),max_dt=max(durations)))
        budgets.extend(radiation(steps,folder))
        doses.extend(lw_history(root,name,steps,folder,start=start))
        files = {}
        for row in steps:
            step = int(row["step"])
            path = folder/f"trial-{step}.h5"
            _,clock,state = read(path,precise=True)
            check(clock==stamp(row,"time") and clock not in files,"Invalid face clock")
            elapsed = remaining(epoch,clock)
            files[clock] = path
            for j in (31,32,33,34):
                i = j-1
                f = state["F_1"][i]
                r = state["r"]
                faces.append(dict(parts=n,step=step,elapsed_s=elapsed,dt_s=row["dt_s"],
                                  face=j,r_cm=r[i],outer_shell_light_s=(r[i+1]-r[i])/2.99792458e10,
                                  flux=f,delta_from_start=f-initial["F_1"][i],
                                  T_K=state["T"][i],energy=state["E_1"][i]))
        check(files[grid[-1]]==end and all(t in files for t in grid),"Missing time")
        for t in grid[1::2]:
            check(t in previous,"Coarser grid missed a common clock")
            for row in profiles(previous[t],files[t]):
                gaps.append(dict(coarse=n//2,fine=n,elapsed_s=remaining(epoch,t),**row))
        previous = files
    for name,data in (("work",work),("radiation",budgets),("exposure",doses),
                      ("faces",faces),("profiles",gaps)):
        save(out/(name+".csv"),data)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checkpoint assertions")
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--polish",action="store_true")
    parser.add_argument("--retry",type=int,choices=(855,858))
    parser.add_argument("--fine",action="store_true")
    report(**vars(parser.parse_args()))
