"""Check the rate-only control, exact restart and timestep convergence near 2000 K."""
from pathlib import Path
import subprocess
import sys

from check_hd_crossing import check, clock_after, compare, describe, save, stamp, summary, trajectory
from cloud_boundary_work import records


def path(trial, row):
    return trial/f'trial-{row["step"]}.h5'


def profiles(a, b, epoch, case):
    return [dict(epoch=epoch,case=case,**r) for r in compare(a,b)]


def controls(root, rate, trial, out, *, match_only=False):
    out.mkdir()
    _, rate_match, rate_end = check(root,rate,out/"rate",match_only=match_only)
    _, match, end = check(root,trial,out/"cross",match_only=match_only)
    initial = root/"ck/ck_000000423.h5"
    first = rate/"trial-423.h5"
    diff = profiles(initial,first,423,"rate_vs_original")
    diff += profiles(first,trial/"trial-423.h5",423,"combined_vs_rate")
    diff += profiles(rate_match,match,451,"combined_vs_rate")
    if not match_only:
        diff += profiles(rate_end,end,"extension","combined_vs_rate")
    save(out/"controls.csv",diff)


def refinement(trial, refined, out):
    if not __debug__:
        raise ValueError("Assertions required for trajectory checks")
    anchor,first = [r for r in records(trial/"sequence.csv") if r["step"] in ("436","437")]
    base = path(trial,anchor)
    assert describe("start",base)["peak_K"] < 2000
    restart = refined/"restart"
    subprocess.run(["h5diff","-q",path(trial,first),path(restart,first)],check=True)
    for name in ("sequence.csv","radiation.csv"):
        row, = [r for r in records(trial/name) if r["step"]=="437"]
        resumed, = records(restart/name)
        if name=="sequence.csv":
            # The last endpoint sweep lives only in H2Coupling.last.
            # Its first use after a cold restart is a fresh transfer.
            assert int(resumed.pop("transfers"))==int(row.pop("transfers"))+1
            assert int(resumed.pop("reuses"))==int(row.pop("reuses"))-1
        assert resumed==row
    work, states, differences = [], [], []
    previous = None
    proposal = float(anchor["next_s"])
    stop = clock_after(stamp(anchor,"time"),proposal)
    target = dict(time_s=stop[0],time_lo_s=stop[1])
    for parts in (1,2,4):
        folder = refined/str(parts)
        goals = [clock_after(stamp(anchor,"time"),proposal*(i/parts)) for i in range(1,parts+1)]
        steps,end = trajectory(None,folder,436,anchor,[target],anchor=base,targets=goals)
        assert len(steps)==parts and all(float(r["dt_s"])==proposal/parts for r in steps)
        states.append(describe(parts,end))
        work.append(summary(parts,steps))
        if previous:
            differences.extend(profiles(previous,end,"native",f"{parts}_vs_{parts//2}"))
        previous = end
    assert all(r["duration_s"]==proposal for r in work)
    out.mkdir()
    save(out/"refinement.csv",differences)
    save(out/"refined_states.csv",states)
    save(out/"refined_work.csv",work)


if __name__=="__main__":
    if sys.argv[1]=="--native":
        refinement(*map(Path,sys.argv[2:]))
    elif sys.argv[1]=="--match":
        controls(*map(Path,sys.argv[2:]),match_only=True)
    else:
        controls(*map(Path,sys.argv[1:]))
