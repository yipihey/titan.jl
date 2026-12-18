"""Compare adaptive replays at one two-word clock across a managed restart."""
import json
from math import fsum
from pathlib import Path
import sys
import tomllib

from check_accepted_exchange import audit
from check_growth_window import trajectory
from check_precision_defect import fluxes, peaks
from check_remainder_solve import trace
from check_thermal_grid import profiles
from cloud_prefix import file_digest, pinned_provenance
from cloud_spectrum import checkpoint
from compare_cloud_states import read
from compare_projection_window import records, reference_window, save, summary
from explorer.verify import check_cloud_frame
from refinement_cost import stamp


def check_handoff(work,run):
    stop,latest=(tomllib.loads((work/f"handoff-{name}.toml").read_text())
                 for name in ("status","latest"))
    assert stop["state"]=="wall_budget" and stop["step"]==stop["snapshot_step"]==latest["step"]==1181
    assert latest["sha256"]==file_digest(checkpoint(run,1181))
    assert all(file_digest(run/(name+".toml"))==latest[name] for name in ("boundary","config"))
    start,resume=map(json.loads,(work/"commands.jsonl").read_text().splitlines())
    provenance=json.loads((run/"provenance.json").read_text())
    assert start["git"]==resume["git"]==provenance["git"] and start["args"]==provenance["args"]
    assert resume["args"][0]=="resume" and start["time"]<stop["updated"]<=resume["time"]
    export=run/"export"
    meta=json.loads((export/"frames.json").read_bytes())
    with (export/"frames.f32").open("rb") as data:
        for step,f in zip(range(1180,1185),meta["frames"],strict=True):
            scalars=dict(zip(meta["scalars"],f["s"],strict=True))
            assert scalars["step"]==step and data.tell()==f["off"] and f["n"]==101
            fields={k:data.read(4*f["n"]) for k,_ in meta["fields"]}
            _,clock,state=read(checkpoint(run,step),precise=True)
            check_cloud_frame(scalars,fields,state,clock)
            if step==1181:
                assert stamp(stop,"time")==clock
        assert not data.read(1)


def totals(name,steps,path):
    r=list(records(path))
    assert [a["step"] for a in r]==[a["step"] for a in steps]
    peak=max(r,key=lambda x:float(x["relative"]))
    return dict(summary(name,steps),signed_rad=fsum(float(a["signed_erg"]) for a in r),
                ratio=peak["relative"],shell=peak["shell"],group=peak["group"],
                max_error=max(float(a["error_estimate" if name=="managed" else "err_est"]) for a in steps))


def compare(work,out):
    run=work/"later"
    pin=run/"pin"
    pinned_provenance(run,pin/"prefix.sha256",range(1180,1185))
    check_handoff(work,run)
    first=next(iter(records(pin/"diagnostics.csv")))
    cfg,clock,initial=read(checkpoint(run,1180),precise=True)
    assert clock==stamp(first,"time")
    managed=reference_window(pin,1180,1184,slice_clock=clock)
    goal=stamp(managed[-1],"time")
    result=[totals("managed",managed,pin/"radiation_budget.csv")]
    paths={"managed":checkpoint(run,1184)}
    flux={}
    stages,local=[],[]
    for name in ("probe","low"):
        folder=work/("later-"+name)
        steps,path=trajectory(run,folder,1180,first,managed,targets=[goal])
        result.append(totals(name,steps,folder/"radiation.csv"))
        paths[name]=path
        flux[name]=fluxes(initial,folder,steps)
        if name=="probe":
            audit(folder,len(steps),stages,local)
        else:
            trials=list(trace(folder,len(steps)))
    out.mkdir()
    save(out/"work.csv",result)
    save(out/"stages.csv",stages)
    save(out/"local.csv",local)
    save(out/"trials.csv",trials)
    save(out/"peak.csv",peaks(cfg,initial,flux,("probe","low"),interior=False))
    save(out/"profiles.csv",(dict(left=a,right=b,**row)
        for a,b in (("managed","probe"),("managed","low"),("probe","low"))
        for row in profiles(paths[a],paths[b])))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this verification")
    compare(*map(Path,sys.argv[1:]))
