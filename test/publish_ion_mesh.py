"""Publish verified Run 69 spatial trials alongside the original 100 shells."""
import json
from pathlib import Path
import sys
import tomllib

from check_ion_clock import verify
from check_ion_mesh import CASES,LIMIT,check,lw_alone
from clock_profiles import MESH_COUNTS,publish,signature


def refresh(root,control,source,boundary,out):
    out.mkdir(exist_ok=True)
    runs=[control,*(root/name for name in CASES)]
    contracts=[tomllib.loads((run/"step-1/checkpoint/latest.toml").read_text())["contract"]
               for run in runs]
    for c in contracts[1:]:
        for key in ("inputs","source_contract","solver","boundary","start","limit"):
            assert c[key]==contracts[0][key]
    steps,rows,_,_,stop=verify(control,source,boundary,LIMIT)
    assert (steps[-1]["time"],steps[-1]["time_lo"])==(stop,0.)
    manifest=json.dumps(dict(signatures=list(map(signature,contracts)),target=stop),sort_keys=True)
    file=out/"bundle.json"
    if file.exists() and file.read_text()!=manifest:
        raise ValueError("Use a fresh profile directory for another experiment")
    publish(out/"1.bin",contracts[0],stop,steps,rows)
    for i,name in enumerate(CASES,1):
        report,steps,rows,costs,_,target=check(runs[i],name,control/"step-1",source,boundary)
        assert stop==target and report[-1]["last"]==MESH_COUNTS[i]
        alone=lw_alone(runs[i],steps,costs)
        publish(out/f"{i+1}.bin",contracts[i],target,steps,rows,zones=MESH_COUNTS[i])
        print(name,len(steps),steps[-1]["time"],"corrections",sum(c["corrections"] for c in costs),
              "lw_largest",sum(c["largest"] for c in costs),"lw_alone",alone,flush=True)
    if not file.exists():
        file.write_text(manifest)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected ROOT CONTROL SOURCE BOUNDARY NEW_VIEW")
    refresh(*map(Path,sys.argv[1:]))
