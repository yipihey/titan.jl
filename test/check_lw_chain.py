"""Reconcile ordinary, predictor and full-system checks on a continuation."""
from collections import Counter
from pathlib import Path
import sys

from check_stream_lw_blocks import check, rows
from check_lw_moments import write_rows


def solve_block(path, budget=8):
    _, final, resolved = check(path,None,1e-6,"Val{:response}()",budget=budget)
    return final, resolved


def verify(path):
    choices = rows(path/"choices.csv")
    checks = iter(rows(path/"verification.csv"))
    incoming = iter(rows(path/"incoming.csv"))
    rejected = rows(path/"rejections.csv") if (path/"rejections.csv").exists() else []
    steps = rows(path/"steps.csv")
    restarts = rows(path/"restart.csv")
    rejected_ids = {r["solve"] for r in rejected}
    first, resolved = solve_block(path)
    counts = Counter()
    work = Counter()
    records = []
    for i,c in enumerate(choices):
        step,solve = c["step"],c["solve"]
        counts[solve] += 1
        repeat = int(c["pass"])
        assert repeat == counts[solve] and solve not in rejected_ids
        if repeat == 1:
            folder = path
            last, cells = first, resolved
        else:
            folder = path/f"repeat-{solve}-{repeat}"
            last, cells = solve_block(folder)
        key = (step,solve,"midpoint" if repeat == 1 and c["theta"]=="1.0" else "recorded")
        root = last[key]
        assert c["ordinary"] == root["status"] and c["first_updates"] == root["iter"]
        assert c["theta"] == root["theta"] and float(c["dt"]) > 0
        fallback = c["ordinary"] != "resolved"
        assert c["fallback"] == str(fallback).lower()
        if fallback:
            trial = folder/f"guess-{solve}"
            last,cells = solve_block(trial)
            key = (step,solve,"recorded")
            root = last[key]
            assert c["extra_updates"] == root["iter"]
            guesses = rows(trial/"guess.csv")
            assert len(guesses)==100
            for a,b in zip(guesses,rows(trial/"shells.csv")[:100],strict=True):
                assert a["J_energy"]==b["E"] and a["H_flux"]==b["F"]
                assert all(a[k]==b[k] for k in ("step","solve","k"))
        else:
            assert c["extra_updates"] == "0"
        assert root["status"] == c["status"]
        if c["status"] != "resolved":
            assert i==len(choices)-1 and int(step)==int(steps[-1]["step"])+1
            assert not (path/f"checkpoint-{step}").exists()
            break
        a,b = next(incoming),next(checks)
        assert all(a[k]==b[k]==c[k] for k in ("step","solve","theta"))
        ok = a["admissible"]=="true" and max(float(a[k]) for k in ("norm","trueres","dmax"))<=float(a["tol"])
        assert ok == (a["ok"]=="true") and float(a["tol"])==1e-6
        inspected, solved = solve_block(folder/f"check-{solve}",0)
        recheck = (step,solve,"recorded")
        assert inspected[recheck]["status"] == b["status"]
        if ok:
            assert b["status"]=="resolved" and b["after"]=="1" and b["dmax"]==a["dmax"]
            for before,after in zip(cells[key],solved[recheck],strict=True):
                assert all(before[k]==after[k] for k in before if k not in ("start","iter"))
        work[step] += int(b["after"]) + (int(b["before"]) if repeat==1 else 0)
        records.append(dict(step=step,solve=solve,stage=c["theta"],attempt=repeat,
                            first=c["first_updates"],extra=c["extra_updates"],fallback=c["fallback"],
                            incoming=a["ok"],direction=a["dmax"],gap=inspected[recheck]["gap"]))
    assert next(incoming,None) is None and next(checks,None) is None
    assert len(first)==len(counts) and len(rejected_ids)==len(rejected)
    ids = sorted(map(int,rejected_ids|counts.keys()))
    assert ids == list(range(1,len(ids)+1))
    for s,r in zip(steps,restarts,strict=True):
        k=s["step"]
        rejected_here = [v for v in rejected if v["step"]==k]
        assert r["step"]==k and int(r["newton_rejections"])>=len(rejected_here)
        assert work[k]>=int(s["niters"])
        if int(r["newton_rejections"])+int(r["error_rejections"])==0:
            assert work[k]==int(s["niters"])
    return records


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Enable assertions and supply PATH OUTPUT")
    write_rows(Path(sys.argv[2]),verify(Path(sys.argv[1])))
