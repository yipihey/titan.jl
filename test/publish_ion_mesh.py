"""Publish verified Run 69 spatial trials alongside the original 100 shells."""
import argparse
import json
from pathlib import Path
import tomllib

from check_ion_clock import read_clock,verify
from check_ion_mesh import CASES,LIMIT,check,lw_alone
from clock_profiles import MeshBundle,FrontBundle,publish,signature
from ion_inner_wave import attempts


def track_lw(run,name,steps,costs):
    """Keep rejected observations separate, including a possible terminal failure."""
    for step in steps:
        step.update(retry_above=0,retry_lw_alone=0)
    for row in attempts(run,name,steps,LIMIT):
        s=steps[row["step"]-1]
        if row["accepted"]:
            s.update(lw_largest=row["lw_largest"],lw_alone=row["lw_alone"])
        else:
            s["retry_above"]+=row["above_target"]
            s["retry_lw_alone"]+=row["lw_alone"]
    assert sum(s["lw_largest"] for s in steps)==sum(c["largest"] for c in costs)
    return sum(s["lw_alone"] for s in steps)


def refresh(root,control,source,boundary,out,front=False):
    out.mkdir(exist_ok=True)
    names=FrontBundle.cases if front else ("base",*CASES)
    kind=FrontBundle if front else MeshBundle
    counts=kind.counts
    runs=[control if name=="base" else root/name for name in names]
    contracts=[tomllib.loads((run/"step-1/checkpoint/latest.toml").read_text())["contract"]
               for run in runs]
    for c in contracts[1:]:
        for key in ("inputs","source_contract","solver","boundary","start","limit"):
            assert c[key]==contracts[0][key]
    stop=read_clock(runs[0]/"step-1")["target"]
    assert all(read_clock(run/"step-1")["target"]==stop for run in runs)
    manifest=json.dumps(dict(signatures=list(map(signature,contracts)),target=stop),sort_keys=True)
    file=out/"bundle.json"
    if file.exists() and file.read_text()!=manifest:
        raise ValueError("Use a fresh profile directory for another experiment")
    for i,(name,run,count) in enumerate(zip(names,runs,counts,strict=True)):
        if name=="base":
            steps,rows,costs,_,target=verify(run,source,boundary,LIMIT)
            assert (steps[-1]["time"],steps[-1]["time_lo"])==(stop,0.)
        else:
            report,steps,rows,costs,_,target=check(run,name,control/"step-1",source,boundary)
            assert report[-1]["last"]==count
        assert stop==target
        alone=track_lw(run,name,steps,costs) if front else lw_alone(run,steps,costs)
        publish(out/f"{i+1}.bin",contracts[i],target,steps,rows,zones=count,extend=front,history=kind.history)
        print(name,len(steps),steps[-1]["time"],"corrections",sum(c["corrections"] for c in costs),
              "lw_largest",sum(c["largest"] for c in costs),"lw_alone",alone,
              "retry_lw_alone",sum(s["retry_lw_alone"] for s in steps) if front else "unreported",flush=True)
    if not file.exists():
        file.write_text(manifest)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("root","control","source","boundary","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--front",action="store_true",help="Audit t8, g8, m4 and m8 instead of the original four grids")
    refresh(**vars(parser.parse_args()))
