"""Compare local shell histories at the union of the two accepted time grids."""
from bisect import bisect_left
import csv
from math import isfinite
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_states import read
from refinement_cost import remaining

FIELDS = ("T","rho","x_chem_2","E_1","E_2")
BANDS = ((117,140),(141,149),(150,180))


def trajectory(root, out, label):
    times, states = [], []
    with Path(__file__).with_name("curves.csv").open() as f:
        for row in csv.DictReader(f):
            if row["label"] != label:
                continue
            i = int(row["step"])
            path = root/"ck"/"ck_000005200.h5" if i==5200 else out/label/f"step-{i}.h5"
            if i!=5200+len(times) or file_digest(path)!=row["sha256"]:
                raise ValueError(f"incorrect checkpoint {path}")
            _,clock,state = read(path,include_h2=False,precise=True)
            if not times:
                start,grid = clock,state["r"]
            t = remaining(start,clock)
            if t!=float(row["seconds"]) or (times and t<=times[-1]) or state["r"]!=grid:
                raise ValueError("clock or grid mismatch")
            times.append(t)
            states.append({k:state[k] for k in FIELDS})
    return grid,times,states


def bracket(times,t):
    i = bisect_left(times,t)
    if i==len(times) or t<times[0]:
        raise ValueError("outside saved times")
    if t==times[i]:
        return i,i,0.
    return i-1,i,(t-times[i-1])/(times[i]-times[i-1])


def peaks(control,trial):
    grid,times,x = control
    other,ts,y = trial
    if grid!=other or times[0]!=ts[0] or times[-1]!=ts[-1] or x[0]!=y[0]:
        raise ValueError("different grids, intervals or initial data")
    worst = {}
    for t in sorted(set(times).union(ts)):
        i,j,f = bracket(times,t)
        m,n,g = bracket(ts,t)
        for field in FIELDS:
            a,b,c,d = x[i][field],x[j][field],y[m][field],y[n][field]
            for low,high in BANDS:
                key = low,high,field
                for k in range(low-1,high):
                    u = a[k]+f*(b[k]-a[k])
                    v = c[k]+g*(d[k]-c[k])
                    if not (isfinite(u) and isfinite(v) and min(u,v)>=0):
                        raise ValueError("invalid gas or radiation sample")
                    delta = abs(v-u)
                    ratio = delta/max(u,v) if max(u,v)>0 else 0.
                    gap = max(0.,min(a[k],b[k])-max(c[k],d[k]),min(c[k],d[k])-max(a[k],b[k]))
                    for metric,value in (("fraction",ratio),("absolute",delta)):
                        index = (*key,metric)
                        if index not in worst or value>worst[index][0]:
                            worst[index] = value,k+1,t,u,v,gap,times[j]-times[i],ts[n]-ts[m]
    for key,record in worst.items():
        yield (*key,*record)


if __name__=="__main__":
    root,out = map(Path,sys.argv[1:])
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("trial first last field metric peak shell seconds control value bracket_gap control_span_s trial_span_s".split())
    base = trajectory(root,out,"opaque")
    for label in ("loose","rtol02"):
        for row in peaks(base,trajectory(root,out,label)):
            writer.writerow([label,*row])
