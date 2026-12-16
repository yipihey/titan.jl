"""Distinguish front arrival differences from pressure at equal mean density."""
import csv
from itertools import pairwise
import math
from pathlib import Path
import struct
import sys

from check_ion_clock import save
from clock_profiles import MeshBundle,HISTORY,SHELL
from report_ion_mesh import parent_values

CASES=(("base",1),("flat",2),("t2",2),("t4",4))


def frames(data,count,n):
    size=struct.Struct("<"+"d"*(len(HISTORY)+count*len(SHELL)))
    assert n*size.size<=len(data)
    for i in range(n):
        frame=size.unpack_from(data,i*size.size)
        h=dict(zip(HISTORY,frame))
        assert h["step"]==i+1
        yield h,[dict(zip(SHELL,frame[k:k+len(SHELL)]))
                 for k in range(len(HISTORY),len(frame),len(SHELL))]


def profiles(bundle,summary,bracket):
    """Read only the independently audited prefix. Recheck both bracketing states."""
    result={}
    for index,(name,parts) in enumerate(CASES):
        count=bundle.counts[index]
        path=f"/data/mesh/{index+1}.bin"
        n=int(summary[name]["count"])
        history=[[] for _ in range(100)]
        cumulative=[{k:0. for k in ("viscosity","compression","group3","line")} for _ in range(100)]
        for h,cells in frames(bundle.read(path),count,n):
            j=0
            for i,r in enumerate(parent_values(cells,parts)):
                row=dict(step=int(h["step"]),time=h["time"],**r)
                if h["step"]>=n-1:
                    saved=bracket[name,row["step"],i+1]
                    assert all(row[k]==float(saved[k]) for k in row)
                end=j+(parts if 11<=i+1<=25 else 1)
                m=[cells[k]["mass"]-(cells[k-1]["mass"] if k else 0.) for k in range(j,end)]
                for key in cumulative[i]:
                    cumulative[i][key]+=math.fsum(w*c[key] for w,c in zip(m,cells[j:end]))/math.fsum(m)
                row.update(cumulative[i])
                history[i].append(row)
                j=end
        result[name]=history
    return result


def csv_rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def compare(view,audit,*,reverse=False):
    bundle=MeshBundle.open(view)
    summary={r["case"]:r for r in csv_rows(audit/"summary.csv")}
    bracket={(r["case"],int(r["step"]),int(r["k"])):r for r in csv_rows(audit/"bracket.csv")}
    runs=profiles(bundle,summary,bracket)
    # Use either endpoint as the reference. Never look beyond the
    # archived prefix or select between multiple compressions.
    for name in ("base","flat","t2"):
        probe,target=("t4",name) if reverse else (name,"t4")
        for history,ref in zip(runs[probe],runs[target],strict=True):
            b=ref[-1]
            assert math.isclose(b["mass"],history[-1]["mass"],rel_tol=64*sys.float_info.epsilon)
            crossings=[(a,c) for a,c in pairwise(history) if a["rho"]<b["rho"]<=c["rho"]]
            common=dict(case=name,k=b["k"],mass=b["mass"],time=b["time"],crossings=len(crossings))
            pair=crossings[0] if len(crossings)==1 else (None,None)
            for side,r in zip(("low","high"),pair):
                row=dict(**common,side=side,step=None if r is None else r["step"],
                         dt=None if r is None else b["time"]-r["time"])
                for k in ("rho","pressure","T","h2","u","compression","viscosity","group3","line"):
                    row[("reference_" if reverse else "fine_")+k]=b[k]
                    row["delta_"+k]=None if r is None else (r[k]-b[k])/(b[k] if k in ("rho","pressure") else 1.)
                yield row


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<4 or sys.argv[4:] not in ([],["--reverse"]):
        raise SystemExit("Expected VERIFIED_VIEW AUDIT NEW_CSV [--reverse]")
    save(Path(sys.argv[3]),list(compare(*map(Path,sys.argv[1:3]),reverse=len(sys.argv)==5)))
