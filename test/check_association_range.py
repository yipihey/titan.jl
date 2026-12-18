"""Verify bounds against pinned production profiles and trace-species replays."""
from hashlib import sha256
from pathlib import Path
import sys

from check_hot_chemistry import verify_inventory
from cloud_ledger_balance import rows
from cloud_prefix import pinned_provenance
from compare_cloud_states import read
from compare_projection_window import records, save
from refinement_cost import stamp


def check(root):
    summary = []
    for name,first,last,interval in (("origin",0,1059,644),("branch",1059,1373,1372),
                                    ("start",0,486,None)):
        data=list(records(root/(name+".csv")))
        assert [int(r["step"]) for r in data]==list(range(first,last+1))
        assert all(0<float(r["central_K"])<=float(r["peak_K"]) and
                   (float(r["peak_K"])>32000)==(int(r["hot_shells"])>0)==(float(r["hot_g"])>0)
                   for r in data)
        if name=="origin":
            assert all((int(r["step"])>=645)==(int(r["hot_shells"])>0) for r in data)
            parent=data[-1]
        elif name=="branch":
            assert all(data[0][k]==parent[k] for k in parent if k!="sha256")
        else:
            assert max(float(r["peak_K"]) for r in data)<32000
            continue
        folder=root/name
        steps=(interval,interval+1)
        pinned_provenance(folder,folder/"pin/prefix.sha256",steps)
        sample=iter(rows(root/(name+"-species.csv")))
        for step in steps:
            rec=data[step-first]
            file=folder/"ck"/f"ck_{step:09d}.h5"
            assert sha256(file.read_bytes()).hexdigest()==rec["sha256"]
            _,clock,s=read(file,precise=True)
            assert clock==stamp(rec,"time")
            T,m=s["T"],s["m"]
            hot=[j for j,t in enumerate(T) if t>32000.]
            assert (T[0],max(T),T.index(max(T))+1,len(hot))==(
                float(rec["central_K"]),float(rec["peak_K"]),int(rec["peak_shell"]),int(rec["hot_shells"]))
            assert sum(m[j+1]-m[j] for j in hot)==float(rec["hot_g"])
            for j in range(len(T)):
                x=next(sample)
                assert (step,j+1)==(x["step"],x["k"])
                a=verify_inventory(s,j,x)
                summary.append(dict(step=step,k=j+1,T=T[j],rho=s["rho"][j],**a))
        assert next(sample,None) is None
    return summary


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected DATA OUTPUT with assertions enabled")
    save(Path(sys.argv[2]),check(Path(sys.argv[1])))
