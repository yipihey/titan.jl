"""Compare accepted H2 iteration histories before the first hot core."""
import json
from pathlib import Path
import sys
import tomllib

from cloud_prefix import clock_after
from compare_cloud_states import read, checkpoint_config
from compare_projection_window import records, save
from refinement_cost import stamp


def history(root,revision):
    assert json.loads((root/"provenance.json").read_text())["git"]==revision
    assert not (root/"changes.patch").stat().st_size
    cfg=tomllib.loads((root/"config.toml").read_text())
    solver=cfg["solver"]
    assert solver["h2_iteration"]=="secant"
    tol=solver["h2_coupling_tol"]
    log=list(records(root/"diagnostics.csv"))
    stages=list(records(root/"h2_stages.csv"))
    steps=list(records(root/"solver.csv"))
    assert len(log)-1==len(steps)==312 and len(stages)==624
    t=(0.,0.)
    assert t==stamp(log[0],"time")
    for i,(r,d) in enumerate(zip(steps,log[1:],strict=True),1):
        a,b=stages[2*i-2:2*i]
        assert int(r["step"])==float(d["step"])==int(a["step"])==int(b["step"])==i
        assert (r["mode"],a["stage"],b["stage"])==("trbdf2","midpoint","endpoint")
        t=clock_after(t,float(r["dt_s"]))
        assert t==stamp(r,"time")==stamp(d,"time")
        if i in (311,312):
            c,epoch,state=read(root/"ck"/f"ck_{i:09d}.h5",precise=True)
            assert cfg==checkpoint_config(c) and t==epoch and float(d["T_c"])==state["T"][0]
        assert all(0<=float(p[k])<=tol for p in (a,b) for k in ("thermal","relative"))
        def total(key):
            return int(a[key])+int(b[key])
        assert int(r["newton"])==total("newton")
        extra=int(r["gmres"])-total("gmres")
        assert extra>=0 and (not extra or int(r["rejected_newton"])+int(r["rejected_error"])>0)
        yield dict(run=root.name,step=i,logn=d["logn_c"],T=d["T_c"],gmres=r["gmres"],
                   other_gmres=extra,transfers=r["h2_transfers"],newton=r["newton"],
                   mid=a["solves"],end=b["solves"],predictions=total("predictions"),
                   first_peak=max(float(p["first_thermal"]) for p in (a,b)),
                   final_peak=max(float(p["thermal"]) for p in (a,b)))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    root,out=map(Path,sys.argv[1:])
    a,b=root/"r95",root/"r96"
    for f in ("config.toml","boundary.toml"):
        assert (a/f).read_bytes()==(b/f).read_bytes()
    left=list(history(a,"5cca66b4375fc5eb9ce5d0da346754240602c9fc"))
    right=list(history(b,"6607545c565d626c57a2536a90d3b4e5048c1388"))
    save(out,left+right)
    for data in (left,right):
        for low,high in ((1,312),(219,229),(302,312)):
            block=data[low-1:high]
            print(data[0]["run"],low,high,{k:sum(int(p[k]) for p in block)
                  for k in ("gmres","other_gmres","transfers","newton","mid","end","predictions")})
