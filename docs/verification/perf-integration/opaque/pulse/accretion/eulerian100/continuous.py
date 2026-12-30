"""Paired IR matching experiments with identical steps from the recovered state."""
import math
import re
import subprocess
import sys
from pathlib import Path

from angular import BATH, N, directions, weights
from compare import rows
from compare_cloud_states import compare, read
from split_interval import file_digest, write


def angular(path):
    _,_,state=read(path,precise=True)
    raw=subprocess.check_output(["h5dump","-y","-m","%.17g","-d","/state/ir_history",path],text=True)
    data=list(map(float,re.search(r"DATA \{([^}]+)\}",raw)[1].replace(","," ").split()))
    for k,energy in enumerate(state["E_1"]):
        samples=list(directions(data,N,k,list(weights(state["r"],k)),BATH))
        yield energy,samples


def storage(before,after):
    changes=[]
    for k,((x,a),(y,b)) in enumerate(zip(angular(before),angular(after),strict=True),1):
        relative=math.fsum(abs(v-u) for u,v in zip(a,b,strict=True))/x
        changes.append((relative,k,abs(math.fsum(a)-x)/x,abs(math.fsum(b)-y)/y))
    peak=max(changes)
    return dict(max_angular_l1=peak[0],shell=peak[1],
                base_gap=max(r[2] for r in changes),continuous_gap=max(r[3] for r in changes))


def audit(base,trial,out):
    def series(root):
        return {(int(r["n"]),int(r["i"])):r for r in rows(root/"steps.csv")}
    x,y=series(base),series(trial)
    samples=[]
    errors=[]
    for n in (1,2):
        for i in range(1,n+2):
            a,b=x[n,i],y[n,i]
            if any(a[k]!=b[k] for k in ("time","time_lo","dt")):
                raise ValueError("different clocks")
        for i in (n,n+1):
            a,b=x[n,i],y[n,i]
            p,q=[root/f"n{n}-{i}.h5" for root in (base,trial)]
            for path,r in ((p,a),(q,b)):
                _,clock,data=read(path,precise=True)
                if clock!=(float(r["time"]),float(r["time_lo"])) or data["E_1"][130]!=float(r["E131"]):
                    raise ValueError("wrong checkpoint")
            samples.append(dict(n=n,i=i,**storage(p,q),base_sha=file_digest(p),continuous_sha=file_digest(q)))
            errors.extend(dict(n=n,i=i,**r) for r in compare(p,q))
    out.mkdir()
    write(out/"angular.csv",samples)
    write(out/"fields.csv",errors)
    for name in ("steps","errors"):
        write(out/(name+".csv"),list(rows(trial/(name+".csv"))))


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
