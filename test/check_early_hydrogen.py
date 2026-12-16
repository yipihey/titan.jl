"""Recompute initial inventories, verify clocks and compare both proton treatments."""
import sys
from pathlib import Path
import tomllib

from check_hot_chemistry import initial_inventory
from check_hydrogen_inventory import compare, indexed, save
from check_ir_mixed_trial import mixed_contract
from check_scatter_window import BASE, digest, rows, snapshot
from compare_cloud_states import checkpoint_config, read


def check(root,series,study):
    old=indexed(study/"original.csv","step","k")
    result=indexed(study/"results.csv","step","k","use")
    sources=rows(study/"sources.csv")
    steps=[int(r["step"]) for r in sources]
    paths={}
    for leg in [BASE,BASE/"continuation",BASE/"through96",*(BASE/f"through{j}" for j in range(110,201,10))]:
        for path in leg.glob("checkpoint-*"):
            n=int(path.name.split("-")[1])
            assert n not in paths
            paths[n]=path
    assert steps==[0,*sorted(paths),*range(201,236)]
    original=tomllib.loads((BASE/"contract.toml").read_text())
    start,mixed=mixed_contract(200)
    previous=-1.
    for row,n in zip(sources,steps,strict=True):
        if n==0:
            file=root/"ck/ck_000000000.h5"
            cfg,clock,state=read(file,precise=True)
            assert checkpoint_config(cfg)==start.config and clock==(0.,0.)
            assert row["dt"]==rows(BASE/"steps.csv")[0]["dt"]
        else:
            path=paths[n] if n<=200 else series/f"checkpoint-{n}"
            file=path/"stream.h5"
            s=snapshot(path,original if n<=200 else mixed)
            clock=s.time,s.time_lo
            assert s.config==start.config
            state=s.state
        assert state["r"]==start.state["r"] and digest(file)==row["digest"]
        assert clock==(float(row["time"]),float(row["low"])) and previous<clock[0]
        previous=clock[0]
        for i in range(100):
            key=(str(n),str(i+1))
            initial=initial_inventory(state,i)
            for k,v in old[key].items():
                if k not in ("step","k"):
                    assert initial[k]==float(v)
            for mode in ("false","true"):
                assert result[(*key,mode)]["dt"]==row["dt"]
    return list(compare(study/"original.csv",study/"results.csv",steps))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected ROOT SERIES STUDY NEW_CSV")
    save(Path(sys.argv[4]),check(*map(Path,sys.argv[1:4])))
