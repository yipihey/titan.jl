"""Compare managed line solver runs across package loading modes and restart."""
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import tomllib

from compare_cloud_states import read, checkpoint_config
from check_guarded_lw import save

FILES=("config.toml","boundary.toml","h2_stages.csv","conservation.csv","radiation_budget.csv",
       "diagnostics.csv","export/frames.json","export/frames.f32","export/track.csv")


def radiation_differences(ref,data,step):
    # Keep the cold mismatch as a measured result. Compare every other
    # dataset exactly and record both values for each unequal LW entry.
    for key in ("E","F"):
        for group in range(1,7):
            field=f"{key}_{group}"
            for k,(a,b) in enumerate(zip(ref[field],data[field],strict=True),1):
                if a!=b:
                    assert group==3 and a*b>0
                    bits=lambda x:struct.unpack("<Q",struct.pack("<d",x))[0]
                    yield dict(step=step,field=field,index=k,cached=a,source=b,
                               spacing=abs(bits(a)-bits(b)))


def check(root,case):
    ref=root/"typed"
    run=root/case
    for name in FILES:
        assert (ref/name).read_bytes()==(run/name).read_bytes(),name
    meta=tomllib.loads((run/"latest.toml").read_text())
    assert meta["step"]==2 and meta["file"]=="ck_000000002.h5"
    assert hashlib.sha256((run/"ck"/meta["file"]).read_bytes()).hexdigest()==meta["sha256"]
    index=json.loads((run/"export/frames.json").read_bytes())
    payload=(run/"export/frames.f32").read_bytes()
    names=[f[0] for f in index["fields"]]
    assert len(names)==len(set(names))
    end=checked=0
    mismatch=[]
    for step,frame in zip(range(3),index["frames"],strict=True):
        file=f"ck/ck_{step:09d}.h5"
        cfg,t,data=read(run/file,precise=True)
        command=["h5diff","-q"]
        if case=="cold":
            command+=["--exclude-path","/state/E","--exclude-path","/state/F"]
            mismatch.extend(radiation_differences(read(ref/file,precise=True)[2],data,step))
        subprocess.run([*command,ref/file,run/file],check=True)
        assert checkpoint_config(cfg)["solver"]["h2_iteration"]=="secant2"
        scalar=dict(zip(index["scalars"],frame["s"],strict=True))
        assert scalar["step"]==step and scalar["T_c"]==data["T"][0]
        assert t==((0.,0.),(2e6,0.),(5e6,0.))[step]
        n=frame["n"]
        assert n==12 and frame["off"]==end
        for field,quantity in (("logT","T"),("logrho","rho"),("xH2","x_chem_2")):
            want=data[quantity]
            if field.startswith("log"):
                want=list(map(math.log10,want))
            p=end+4*n*names.index(field)
            assert payload[p:p+4*n]==struct.pack(f"<{n}f",*want),(case,step,field)
            checked+=n
        end+=4*n*len(names)
    assert end==len(payload)
    with (ref/"solver.csv").open() as a,(run/"solver.csv").open() as b:
        for i,x,y in zip((1,2),csv.DictReader(a),csv.DictReader(b),strict=True):
            assert float(x.pop("wall_s"))>0 and float(y.pop("wall_s"))>0
            if case=="split" and i==2:
                assert (x["h2_transfers"],x["h2_reuses"])==("3","1")
                x.update(h2_transfers="4",h2_reuses="0")
            assert x==y
    print(case,checked,"profile values verified")
    return mismatch


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected RUN_DIRECTORY NEW_DIFFERENCES_CSV")
    for name in ("typed","existing","option","split","cold"):
        mismatch=check(Path(sys.argv[1]),name)
        if name=="cold":
            assert len(mismatch)==15
            save(Path(sys.argv[2]),mismatch)
