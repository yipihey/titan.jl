"""Check for local departures on every matching accepted step of the screened control."""
from pathlib import Path
from math import isfinite
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze import ledger,read,write
from compare import file_digest,remaining


def paired(root,out):
    dest=out/"results"
    curves=ledger(dest/"curves.csv")
    ref,control=([r for r in curves if r["label"]==label] for label in ("reference","scheduled"))
    fields=("rho","T","x_chem_1","x_chem_2","u","E_1","E_2","F_1","F_2")
    peaks={}
    clocks=[]
    start=None
    for a,b in zip(ref,control,strict=True):
        i=int(a["step"])
        assert i==int(b["step"])
        if i==5200:
            assert a["sha256"]==b["sha256"]
            start=read(root/"ck"/f"ck_{i:09d}.h5",precise=True)[1]
            previous=trial_previous=start
            continue
        refpath=root/"ck"/f"ck_{i:09d}.h5" if i<5500 else out/"reference"/f"step-{i}.h5"
        trialpath=out/"scheduled"/f"step-{i}.h5"
        assert a["sha256"]==file_digest(refpath) and b["sha256"]==file_digest(trialpath)
        _,t,x=read(refpath,precise=True)
        _,s,y=read(trialpath,precise=True)
        assert x["r"]==y["r"] and remaining(start,t)==float(a["seconds"]) and remaining(start,s)==float(b["seconds"])
        dt=remaining(previous,t)
        ds=remaining(trial_previous,s)
        assert min(dt,ds)>0
        clocks.append(dict(step=i,delta_s=remaining(t,s),relative_dt=abs(ds-dt)/dt))
        previous,trial_previous=t,s
        for field in fields:
            delta=[v-u for u,v in zip(x[field],y[field],strict=True)]
            k=max(range(len(delta)),key=lambda j:abs(delta[j]))
            scale=max(map(abs,x[field]))
            assert scale>0
            ratio=abs(delta[k])/scale
            assert isfinite(ratio)
            if field not in peaks or ratio>peaks[field]["relative_sup"]:
                peaks[field]=dict(field=field,step=i,index=k+1,reference=x[field][k],
                                  trial=y[field][k],scale=scale,relative_sup=ratio)
    assert len(clocks)==300 and clocks[-1]["delta_s"]==0
    write(dest/"pair_clocks.csv",clocks)
    write(dest/"pair_peaks.csv",list(peaks.values()))


if __name__=="__main__":
    paired(*map(Path,sys.argv[1:]))
