"""Measure warm work and the largest resolved differences in a managed trial."""
from math import fsum
from pathlib import Path
import sys

from check_managed_trial import report, step_rows
from cloud_common_time import bracket, clock, history, time, work
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save


def windows(states, start, end):
    """Count whole steps. Never split the work of a rejected attempt."""
    left, first, _ = bracket(states,start)
    last, right, _ = bracket(states,end)
    check(first<last,"Need at least one complete warm step")
    return (("contained",first,last),("covering",left,right))


def effort(name, run, root, start, end):
    states,log = run
    steps = list(step_rows(name,root/"pin",time(states[0]),log))
    energy = list(records(root/"pin/conservation.csv"))
    for phase,lo,hi in windows(states,start,end):
        totals = work(name,phase,states,log,lo,hi)
        block = energy[lo:hi]
        check([r["step"] for r in block]==[r["step"] for r in log[lo:hi]],"Energy mismatch")
        scale = fsum(abs(float(r[k])) for r in block for k in ("dE_tot","flux_work","src_net"))
        escape = fsum(abs(float(r["h2_escaped_erg"])) for r in block)
        check(scale>0 and escape>0,"No energy scale")
        delta = fsum(abs(float(r["h2_held_erg"])-float(r["h2_escaped_erg"])) for r in block)
        selected = steps[lo:hi]
        yield dict(**totals,begin_offset_s=float(time(states[lo])-start),
                   end_offset_s=float(time(states[hi])-end),
                   retained_solves=sum(int(s["retained_solves"]) for s in selected),
                   held_repeats_min=sum(int(s["held_repeats_min"]) for s in selected),
                   energy_fraction=fsum(abs(float(r["imbalance"])) for r in block)/scale,
                   held_fraction=delta/escape,
                   peak_closure=max(abs(float(s["h2_closure"])) for s in states[lo+1:hi+1]),
                   peak_rad=max(float(s["peak_relative"]) for s in selected))


def interpolate(states, values, target):
    i,j,w = bracket(states,target)
    a,b = values[i],values[j]
    sampled = {k:[x+float(w)*(y-x) for x,y in zip(a[k],b[k],strict=True)] for k in a}
    return sampled,(int(float(states[i]["step"])),int(float(states[j]["step"])),float(w))


def peaks(paths, runs, start, end):
    # A difference of linear interpolants is linear between successive
    # knots of the union. Its absolute maximum occurs at a knot.
    times = {start,end}
    data = {}
    grid = None
    for name,(states,_) in runs.items():
        values = {}
        for i,s in enumerate(states):
            if start<=time(s)<=end:
                times.add(time(s))
            _,stamp,x = read(checkpoint(paths[name],int(float(s["step"]))),precise=True)
            if grid is None:
                grid = x["r"]
            check(stamp==clock(s) and x["r"]==grid and x["T"][0]==float(s["T_c"]),
                  "Clock, grid or temperature mismatch")
            values[i] = {k:x[k] for k in ("T","rho","x_chem_2","u","F_1")}
            for k in ("T_c","L_ph","h2_escape"):
                values[i][k] = [float(s[k])]
        data[name] = values
    best = {}
    for target in sorted(times):
        (a,p),(b,q) = [interpolate(runs[n][0],data[n],target) for n in ("parent","trial")]
        for k in a:
            diff = [y-x for x,y in zip(a[k],b[k],strict=True)]
            i = max(range(len(diff)),key=lambda j:abs(diff[j]))
            if k not in best or abs(diff[i])>abs(best[k]["delta"]):
                best[k] = dict(field=k,index=i+1,elapsed_s=float(target-start),
                               parent=a[k][i],trial=b[k][i],delta=diff[i],
                               parent_left=p[0],parent_right=p[1],parent_weight=p[2],
                               trial_left=q[0],trial_right=q[1],trial_weight=q[2],knots=len(times))
    return best.values()


def compare(root,out,after,ledgers=False):
    if ledgers:
        out.mkdir()
    else:
        report(root,out)
    paths = {name:root/name for name in ("parent","trial")}
    runs = {n:history(p/"pin") for n,p in paths.items()}
    check(time(runs["parent"][0][0])==time(runs["trial"][0][0]),"Different initial clocks")
    stamps = {int(float(s["step"])):time(s) for s in runs["trial"][0]}
    check(after in stamps,"Missing warm start")
    start,end = stamps[after],min(time(s[-1]) for s,c in runs.values())
    save(out/"warm.csv",(r for n,run in runs.items()
                         for r in effort(n,run,paths[n],start,end)))
    if not ledgers:
        save(out/"peaks.csv",peaks(paths,runs,start,end))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<4 or sys.argv[4:] not in ([],["--ledgers"]):
        raise SystemExit("Expected COMPARE NEW_DIRECTORY LAST_COLD_TRIAL_STEP [--ledgers]")
    compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),bool(sys.argv[4:]))
