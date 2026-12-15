"""Compare two nested shell histories at fine-grid clocks inside one coarse step.

The coarse controls must reproduce both the warmup and the following free
step. The matched experiment uses only clocks from the finer grid. Check
each realized step and its binary subdivision without interpolating.
"""
import argparse
from pathlib import Path
import subprocess

from check_radiation_trace import rows, save
from check_supported_window import support_pair, shell, PC_CM
from cloud_prefix import attributes, clock_after, pinned_provenance
from compare_cloud_states import read
from refinement_cost import counts, stamp


def path(root, step):
    return root/"ck"/f"ck_{step:09d}.h5"


def follow(root, start, folder, goals, control=False):
    origin = path(root, start)
    cfg, t, initial = read(origin, precise=True)
    proposal = float(attributes(origin, "/meta/dt_next")[0])
    prior = counts(origin)
    results, halves = {}, [goals[0]]
    i = 0
    for k, row in enumerate(rows(folder/"sequence.csv"), start+1):
        trial = folder/f"trial-{k}.h5"
        config, end, state = read(trial, precise=True)
        assert cfg == config and initial["r"] == state["r"]
        assert state["r"][0] == state["m"][0] == state["u"][0] == 0
        assert min(state["rho"] + state["T"]) > 0
        assert k == int(row["step"]) and i+1 == int(row["goal"])
        assert end == stamp(row, "time") and t < end <= goals[i]
        dt = float(row["dt_s"])
        assert clock_after(t, dt) == end and proposal == float(row["proposal_s"])
        keys = ("/meta/step", "/meta/dt", "/meta/dt_next")
        assert list(map(float, attributes(trial, *keys))) == [k, dt, float(row["next_s"])]
        current = counts(trial)
        assert [a-b for a,b in zip(current,prior,strict=True)] == [
            1, int(row["rejected_newton"]), int(row["rejected_error"])]
        if control or i == 0:
            assert end == goals[i]
            subprocess.run(["h5diff","-q",trial,path(root,k)],check=True)
        else:
            mid = clock_after(t, dt/2)
            assert t < mid < end and clock_after(mid, dt/2) == end
            halves.extend((mid,end))
        prior, proposal, t = current, float(row["next_s"]), end
        results[end] = state
        if end == goals[i]:
            i += 1
    assert i == len(goals)
    return results, halves


def compare(base, pin, fine, fine_pin, folder, out, start, targets):
    assert 0 < start and targets and sorted(set(targets)) == targets
    pinned_provenance(base,pin,[0,start,start+1,start+2])
    pinned_provenance(fine,fine_pin,[0,*targets])
    (x,y,faces), _ = support_pair(base,0,fine,0)
    endpoints = [read(path(fine,k),precise=True) for k in targets]
    free = [read(path(base,k),precise=True) for k in (start+1,start+2)]
    goals = [free[0][1], *(time for _,time,_ in endpoints)]
    assert all(a<b for a,b in zip(goals,goals[1:])) and goals[-1] < free[1][1]
    follow(base,start,folder/"control",[time for _,time,_ in free],control=True)
    matched, schedule = follow(base,start,folder/"matched",goals)
    refined, _ = follow(base,start,folder/"halves",schedule)
    data = []
    for step, (cfg, time, state) in zip(targets,endpoints,strict=True):
        assert cfg == free[0][0] and state["r"] == y.initial["r"]
        assert matched[time]["r"] == x.initial["r"]
        cold = state["T"].index(min(state["T"]))
        for i, hi in enumerate(faces[1:],1):
            lo = faces[i-1]
            row = dict(step=step, time_s=time[0], time_lo_s=time[1],
                       parent=i, first=lo+1, last=hi, coldest=int(lo<=cold<hi),
                       inner_pc=state["r"][lo]/PC_CM, outer_pc=state["r"][hi]/PC_CM,
                       first_K=state["T"][lo], last_K=state["T"][hi-1])
            for name, profile, a, b in (("fine",state,lo,hi),
                                        ("matched",matched[time],i-1,i),
                                        ("halves",refined[time],i-1,i)):
                for key,value in shell(profile,a,b).items():
                    row[name+"_"+key] = value
            data.append(row)
    save(out,data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("base","pin","fine","fine_pin","folder","out"):
        parser.add_argument(key,type=Path)
    parser.add_argument("start",type=int)
    parser.add_argument("targets",type=int,nargs="+")
    compare(**vars(parser.parse_args()))
