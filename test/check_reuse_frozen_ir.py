"""Require identical solver and radiation outputs when reusing frozen IR responses."""
from pathlib import Path
import sys
import subprocess

from check_guarded_lw import contract, costs, native
from check_ir_mixed_trial import audit as mixed
from check_scatter_window import digest, rows, save


def table(path,name):
    data=rows(path/(name+".csv"))
    assert list(range(231,235))==[int(r["step"]) for r in data]
    return data


def compare(base,trial,*,cached):
    # All evaluations outside the IR response itself should be identical.
    logs=lambda folder:{p.relative_to(folder) for p in folder.rglob("*.csv")
                        if p.stem in ("block","shells","material","verification")}
    files=logs(base)
    assert files==logs(trial)
    for p in files:
        assert (base/p).read_bytes()==(trial/p).read_bytes(),p
    summary=[]
    steps=range(231,235)
    reuse=table(trial,"reuse") if cached else [None]*len(steps)
    for n,a,b,r,s,x,y,h,f,g in zip(steps,table(base,"steps"),table(trial,"steps"),
            table(base,"restart"),table(trial,"restart"),table(base,"work"),table(trial,"work"),
            reuse,costs(base,steps),costs(trial,steps),strict=True):
        hits=int(h["reused"]) if cached else 0
        avoided=int(h["sweeps"]) if cached else 0
        if cached:
            assert 0<hits<int(h["calls"]) and 2*hits<=avoided<=int(x["peak"])*hits
        assert a["calls"]==x["calls"] and b["calls"]==y["calls"]
        assert a==dict(b,calls=str(int(b["calls"])+hits))
        assert int(x["sweeps"])==int(y["sweeps"])+avoided
        assert r==dict(s,bytes=r["bytes"])
        assert f["blocks"]==g["blocks"] and f["joint"]==g["joint"]
        assert native(base,n)==native(trial,n)
        expected=contract(base,n,False)
        if cached:
            name="reuse_frozen_ir.jl"
            expected["methods"][name]=digest(Path(__file__).resolve().parents[1]/"scripts"/name)
        assert contract(trial,n,False)==expected
        for root,row in ((base,r),(trial,s)):
            assert (root/f"checkpoint-{n}/stream.h5").stat().st_size==int(row["bytes"])
        subprocess.run(["h5diff","-q",base/f"step-{n}.h5",trial/f"step-{n}.h5"],check=True)
        for field in ("step","angular_sha256","bath","h","q","shift","χ"):
            subprocess.run(["h5diff","-q",base/f"checkpoint-{n}/stream.h5",
                            trial/f"checkpoint-{n}/stream.h5","/"+field],check=True)
        summary.append(dict(step=n,dt=a["dt"],calls=int(x["calls"]),hits=hits,sweeps=int(x["sweeps"]),
            avoided=avoided,inner_before=x["inner"],inner_after=y["inner"],time_before=f["time"],
            time_after=g["time"],compile_before=f["compile"],compile_after=g["compile"],
            bytes_before=f["bytes"],bytes_after=g["bytes"],rss_before=f["rss"],rss_after=g["rss"]))
    return summary


def audit(archived,control,trial,series,project,out):
    validation=compare(archived,control,cached=False)
    result=compare(control,trial,cached=True)
    out.mkdir()
    save(out/"control.csv",validation)
    save(out/"reuse.csv",result)
    mixed(series,trial,230,234,out/"transport",lw_project=project,reuse=True)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=7:
        raise SystemExit("Expected ARCHIVED CONTROL TRIAL SERIES LW_PROJECT NEW_DIR")
    audit(*map(Path,sys.argv[1:]))
