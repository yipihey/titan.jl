"""Build read-only cloud profiles from independently verified complete steps."""
import json
from pathlib import Path
import sys
import tomllib

from check_ion_clock import read_clock,verify
from clock_profiles import LEVELS,publish,signature


def refresh(root,source,boundary,out,*,report=None):
    out.mkdir(exist_ok=True)
    contracts=[tomllib.loads((root/f"level{i}/step-1/checkpoint/latest.toml").read_text())["contract"]
               for i in range(1,len(LEVELS)+1)]
    signatures=list(map(signature,contracts))
    target=read_clock(root/"level1/step-1")["target"]
    manifest=json.dumps(dict(signatures=signatures,target=target),sort_keys=True)
    file=out/"bundle.json"
    if file.exists() and file.read_text()!=manifest:
        raise ValueError("Use a new destination for a different experiment")
    for i,limit in enumerate(LEVELS,1):
        run=root/f"level{i}"
        count=len(list(run.glob("step-*")))
        history,rows,costs,rejected,stop=verify(run,source,boundary,limit,count)
        meta=tomllib.loads((run/"step-1/checkpoint/latest.toml").read_text())
        contract=meta["contract"]
        assert target==stop and contract==contracts[i-1]
        if report is not None:
            assert (history[-1]["time"],history[-1]["time_lo"])==(target,0.)
            assert contract==dict(contracts[0],limit=limit)
            report(run,limit,history,rows,costs,rejected)
        publish(out/f"{i}.bin",contract,stop,history,rows)
        print(limit,count,history[-1]["time"],flush=True)
    if not file.exists():
        file.write_text(manifest)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected LEVEL_ROOT SOURCE BOUNDARY PROFILE_DIR")
    refresh(*map(Path,sys.argv[1:]))
