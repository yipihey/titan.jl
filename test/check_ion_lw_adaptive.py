"""Check the new controller trajectory without assuming matching intermediate times."""
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import sys
import tomllib

from check_ion_chemical_clock import chemical_controls, chemistry, compare, verify_history
from check_ion_cloud_span import STOP
from check_ion_origin import conditional, digest, original, save, table
from check_ion_origin_refine import END, surface
from check_ion_radhydro import material


def check(base,run,trial,out):
    initial,cfg,halo,rate,dt=original(base/"initial")
    start=table(base/"first/balanced-1","start")
    bath=table(run/"step-1","bath")[0]["E"]
    parent=run/"step-147/checkpoint"
    copied=trial.parent/(trial.name+".parent")
    expected=tomllib.loads((parent/"latest.toml").read_text())["contract"]
    checksum=digest(parent/"state.toml")
    assert digest(copied/"state.toml")==checksum
    driver=expected["driver"].copy()
    for key in ("ion_lw_sweep","ion_lw_adaptive"):
        driver[key]=digest(Path("test")/(key+".jl"))
    updated=dict(expected,driver=driver,branch=dict(step=147,sha256=checksum))
    meta=tomllib.loads((copied/"latest.toml").read_text())
    assert meta["contract"]==updated and meta["sha256"]==checksum
    history=[]
    final=[]
    with TemporaryDirectory() as tmp:
        stage=Path(tmp)
        for n in range(1,148):
            (stage/f"step-{n}").symlink_to((run/f"step-{n}").resolve())
        for f in trial.iterdir():
            assert f.name.startswith("step-") and not f.is_symlink()
            (stage/f.name).symlink_to(f.resolve())
        def collect(s,old,new,mass,halo,rows):
            n=s["step"]
            if n<148:
                return
            path=stage/f"step-{n}"
            groups=table(path,"groups")
            surface(path,groups[-6],old,new,mass,bath,True)
            passes=table(path,"sweep")
            assert len(passes)==s["passes"]
            history.append(dict(step=n,time=s["time"],lo=s["time_lo"],dt=s["dt"],
                work=s["work"],angular=sum(int(x["sweeps"]) for x in passes),
                criterion=s["criterion"],peak=s["change"],L=s["L"],whole=s["whole"],
                **chemistry(new[0])))
            if (s["time"],s["time_lo"])==(STOP,0.):
                final.extend(dict(**chemistry(b),r=b["r"],lw=groups[6*i+2]["E"],ir=groups[6*i]["E"])
                             for i,b in enumerate(new))
        _,_,_,failed,target=verify_history(stage,None,initial,cfg,halo,rate,expected,conditional(start),
                    collect,targets=(dt,END,STOP),measure=chemical_controls,branch=(148,updated))
    assert not failed and target==STOP and len(final)==len(start)
    ref=[]
    end=run/"step-175"
    groups=table(end,"groups")
    for k,(gas,face) in enumerate(zip(table(end,"gas"),table(end,"faces"),strict=True)):
        ref.append(dict(**chemistry(dict(gas,**material(gas),u=face["u"])),r=face["r"],
                        lw=groups[6*k+2]["E"],ir=groups[6*k]["E"]))
    differences=compare(dict(adaptive=final,c10=ref),"adaptive","c10")
    print("Adaptive",len(history),sum(r["work"] for r in history),math.fsum(r["dt"]*r["L"] for r in history))
    out.mkdir()
    save(out/"history.csv",history)
    save(out/"differences.csv",differences)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected ORIGINAL_BASE C10 TRIAL OUTPUT")
    check(*map(Path,sys.argv[1:]))
