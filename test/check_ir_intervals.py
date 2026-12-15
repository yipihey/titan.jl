"""Compare already verified proposal trajectories at exactly shared clocks."""
from decimal import localcontext
import math
from pathlib import Path
import sys

from check_cloud_ir_window import compare, verify_distributed_parent
from check_radiation_trace import rows, save
from cloud_ray_balance import balance, history, ray_grid
from compare_cloud_states import read


def comparison(root,parent,folders,levels,out):
    checkpoint=parent/"trial-595.h5"
    verify_distributed_parent(checkpoint,595)
    cfg,r,bath,shells=ray_grid(root/"ck/ck_000000000.h5")
    _,t0,initial=read(checkpoint,precise=True)
    times={}
    results=[]
    diff=[]
    for n in levels:
        for kind,folder in folders.items():
            series=folder/f"bins-{n}"
            costs=rows(series/"cost.csv")
            steps=rows(series/"sequence.csv")
            assert len(costs)==len(steps)==n
            for i,(row,cost) in enumerate(zip(steps,costs,strict=True),1):
                path=series/f"trial-{595+i}.h5"
                config,t,state=read(path,precise=True)
                assert config==cfg and state["r"]==r==initial["r"]
                assert row["step"]==cost["step"]==str(595+i)
                assert t==times.setdefault(i/n,t) and t>t0
                b=balance(bath,shells,history(path,len(shells)),state["E_1"],state["ir_lo"],53)
                results.append(dict(method=kind,n=n,i=i,T27=state["T"][26],E53=state["E_1"][52],
                                    F53=state["F_1"][53],**b,**cost))
            if kind=="constant":
                base=state
                reference=steps
            else:
                for item in compare(base,state):
                    diff.append(dict(method=kind,n=n,**item))
                for key in ("escaped_erg","flux_work"):
                    a,b=(math.fsum(float(x[key]) for x in table) for table in (reference,steps))
                    diff.append(dict(method=kind,n=n,field=key,kind="relative",index=None,
                                     location="interval",original=a,trial=b,error=abs((b-a)/a)))
    verify_distributed_parent(checkpoint,595)
    save(out/"storage.csv",results)
    save(out/"differences.csv",diff)


def check_restart(parent,restart):
    """Audit both stages separately from the checkpoint equality check."""
    saved=rows(parent/"sequence.csv")
    cold,=rows(restart/"sequence.csv")
    assert len(saved)==2 and saved[1]["step"]==cold["step"]=="597"
    assert {k for k in cold if cold[k]!=saved[1][k]}=={"goal","transfers","reuses"}
    assert (int(cold["transfers"]),int(cold["reuses"]))==(int(saved[1]["transfers"])+1,0)
    assert int(saved[1]["reuses"])==1
    for file in ("faces.csv","link.csv"):
        before,after=rows(parent/file),rows(restart/file)
        assert len(before)==2*len(after)>0
        for a,b in zip(before[len(after):],after,strict=True):
            assert int(a.pop("id"))==int(b.pop("id"))+2
            assert a==b
    for j in (1,2):
        assert (parent/f"old-{j+2}.bin").read_bytes()==(restart/f"old-{j}.bin").read_bytes()


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<9:
        raise RuntimeError("Expected RUN PARENT CONSTANT SHAPE FIT COLD OUT BINS... with assertions")
    with localcontext() as context:
        context.prec=80
        folders=dict(zip(("constant","shape","fit"),map(Path,sys.argv[3:6]),strict=True))
        check_restart(folders["fit"]/"bins-2",Path(sys.argv[6])/"bins-1")
        comparison(Path(sys.argv[1]),Path(sys.argv[2]),folders,list(map(int,sys.argv[8:])),Path(sys.argv[7]))
