"""Audit the special case of one repeated BDF endpoint after line closure.

A paired replay has an exact warm-up and a second step with one halving.
The ordinary cost verifier deliberately requires a material solve failure.
Here every material solve must converge. Require a distinct IR veto in
the instrumented trial and account for all retained work individually.
"""
import csv
import math
from pathlib import Path
import sys

from check_cloud_newton_tail import material
from check_radiation_trace import rows
from cloud_prefix import pinned_provenance
from cloud_retry_cost import stage_groups, flag, GAMMA, C2

TABLES = ("solves", "closure", "exits", "gas", "transfer", "iterations", "linear", "trials")


def read_trace(folder):
    if (folder/"cauchy.csv").exists():
        raise ValueError("Unexpected fallback correction")
    return {key: rows(folder/(key+".csv")) for key in TABLES}


def selected(table, first, last):
    return [r for r in table if first <= int(r["solve"]) <= last]


def same_rows(a, b, solve_offset, work_offset):
    for x, y in zip(a, b, strict=True):
        assert x.keys() == y.keys()
        for key in x:
            if key == "solve":
                assert int(x[key])-int(y[key]) == solve_offset
            elif key == "gmres_total":
                assert int(x[key])-int(y[key]) == work_offset
            elif key != "elapsed":
                assert x[key] == y[key], (key, x, y)


def repeat(trace, original, duplicate):
    a, b = original["first"], duplicate["first"]
    assert b-a == duplicate["last"]-b+1
    # The first attempt tried one extra linear solve with the previous
    # stage band. It was replaced by fresh assembly at the same iterate.
    extra = selected(trace["linear"], a, a)[0]
    assert flag(extra, "reuse") and int(extra["iteration"]) == 1
    for key, data in trace.items():
        left = selected(data, a, b-1)
        right = selected(data, b, duplicate["last"])
        if key in ("linear", "iterations"):
            assert len(left) == len(right)+1 and left[0]["iteration"] == left[1]["iteration"] == "1"
            left = left[1:]
        if key == "solves":
            left[0] = dict(left[0], gmres=str(int(left[0]["gmres"])-int(extra["iters"])))
        same_rows(right, left, b-a, duplicate["gmres"])


def check_shared_updates(trace, stages):
    """Distinguish a stale final-call flag from no shared step in this pair."""
    for stage in stages:
        if stage["stage"] != "endpoint":
            continue
        first, last = stage["first"], stage["last"]
        assert last > first
        def initial(table, solve):
            return [r for r in selected(trace[table],solve,solve) if r["iteration"]=="1"]
        calls = initial("linear",first)
        # Both accepted endpoints use the shared band. On the failed
        # endpoint the initial correction is replaced before line search.
        assert [flag(r,"reuse") for r in calls] == ([True] if stage["accepted"] else [True,False])
        trial, = initial("trials",first)
        assert trial["kind"]=="newton" and float(trial["after"])<=float(trial["threshold"])
        # A shared-band line search requires at least a factor two
        # reduction. The fresh Newton direction uses ordinary Armijo.
        assert (float(trial["threshold"])==0.5*float(trial["before"])) == stage["accepted"]
        for solve in range(first+1,last+1):
            assert not flag(initial("linear",solve)[0],"reuse")


def compare(root, prefix, base, trial, anchor):
    step = anchor+1
    pinned_provenance(root, prefix/"prefix.sha256", [anchor-1, anchor, step])
    logs = {int(r["step"]): r for r in rows(prefix/"solver.csv")}
    assert all(logs[i]["mode"] == "trbdf2" and int(logs[i]["rejected_error"]) == 0
               for i in (anchor, step))
    assert [int(logs[i]["rejected_newton"]) for i in (anchor,step)] == [0,1]
    dt = float(logs[step]["dt_s"])
    warm = float(logs[anchor]["dt_s"])
    expected = [(anchor,1,True,warm), (step,1,False,2*dt), (step,2,True,dt)]
    trace = read_trace(base)
    groups = stage_groups(base)
    total = 0
    for r in trace["linear"]:
        assert flag(r,"ok") and flag(r,"met")
        total += int(r["iters"])
        assert int(r["gmres_total"]) == total
    stages = []
    for k, attempt, accepted, duration in expected:
        for name in (["midpoint","endpoint"] if accepted else ["midpoint","endpoint","duplicate"]):
            group = groups.popleft()
            first, last = int(group[0]["solve"]), int(group[-1]["solve"])
            stage_dt, theta = (GAMMA*duration, .5) if name == "midpoint" else (C2*duration, 1.)
            for r in group:
                assert int(r["step"]) == k and float(r["stage_dt"]) == stage_dt and float(r["theta"]) == theta
                assert flag(r,"converged") and not flag(r,"predicted") and int(r["ncauchy"])==0
                i = int(r["solve"])
                closure, = selected(trace["closure"], i, i)
                errors = [float(closure[q]) for q in ("relative","thermal")]
                assert all(0 <= value < math.inf for value in errors)
                assert (max(errors) <= float(closure["limit"])) == (i == last)
                assert sum(int(x["iters"]) for x in selected(trace["linear"], i, i)) == int(r["gmres"])
            sweeps = selected(trace["transfer"], first, last)
            assert [int(t["iteration"]) for t in sweeps] == list(range(len(group)+1))
            stages.append(dict(step=k, attempt=attempt, accepted=accepted, stage=name, first=first, last=last,
                               newton=sum(int(r["niters"]) for r in group),
                               gmres=sum(int(r["gmres"]) for r in group),
                               transfers=sum(int(t["transfers"]) for t in sweeps),
                               reuses=sum(int(t["reuses"]) for t in sweeps)))
    assert not groups
    for h in (anchor,step):
        for field in ("newton","gmres","transfers","reuses"):
            actual = sum(s[field] for s in stages if s["step"]==h and (s["accepted"] or field!="newton"))
            key = "h2_"+field if field in ("transfers","reuses") else field
            cold = {"transfers":1,"reuses":-1}.get(field,0) if h==anchor else 0
            assert actual == int(logs[h][key])+cold
    list(material(root,base,stages))
    check_shared_updates(trace,stages)
    original, duplicate = stages[3:5]
    repeat(trace,original,duplicate)
    if trial is not None:
        guarded = read_trace(trial)
        cut = duplicate["first"]-1
        count = duplicate["last"]-cut
        for key, data in trace.items():
            same_rows(selected(data,1,cut),selected(guarded[key],1,cut),0,0)
            same_rows(selected(data,cut+count+1,math.inf),selected(guarded[key],cut+1,math.inf),
                      count,duplicate["gmres"])
        decision, = rows(trial/"fallback.csv")
        assert int(decision["step"])==step and int(decision["solve"])==cut
        assert all(not flag(decision,key) for key in ("accepted_cross","cross_lift","changed_rows","retry"))
        expected = [s for s in stages if s is not duplicate]
        for s, ir in zip(expected, rows(trial/"infrared.csv"), strict=True):
            assert int(ir["step"])==s["step"] and int(ir["solve"])==s["last"]-(count if s["first"]>cut else 0)
            assert flag(ir,"converged") == (s is not original)
            assert all(math.isfinite(float(ir[key])) for key in ("J","shift","mean"))
            assert float(ir["J"])+float(ir["shift"])==float(ir["mean"])
            assert flag(ir,"bad")== (float(ir["mean"])<=0 or float(ir["J"])<=0)
            if s is original:
                assert float(ir["J"])>0 and float(ir["mean"])<=0
                end, = selected(trace["exits"],cut,cut)
                assert ir["k"]==end["peak_node"] and end["peak_row"]=="6"
    return stages


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    root, prefix, base, trial, anchor = sys.argv[1:]
    stages = compare(Path(root),Path(prefix),Path(base),None if trial=="-" else Path(trial),int(anchor))
    output = csv.DictWriter(sys.stdout,fieldnames=stages[0],lineterminator="\n")
    output.writeheader()
    output.writerows(stages)
