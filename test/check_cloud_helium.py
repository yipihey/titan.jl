"""Check helium rates and their stationary solution with atomic coefficients held fixed."""
import csv
from itertools import groupby
import math
from pathlib import Path
import sys

from check_radiation_trace import read, rows
from cloud_prefix import pinned_provenance


def sample(r,state):
    k = int(r["k"])-1
    x,y = float(r["Heplus"]),float(r["Hepp"])
    for col,name in (("rho","rho"),("T","T"),("Hplus","x_chem_1"),
                     ("Heplus","x_chem_3"),("Hepp","x_chem_4")):
        assert float(r[col]) == state[name][k]
    s,a,t,b,u,v = [float(r[key]) for key in ("S1","A1","S2","A2","dx1","dx2")]
    assert 0<=x<=1 and 0<=y<=1-x and min(s,a,t,b)>=0
    ground=float(r["Heplus_1s"])
    assert 0<=ground<=x+3*math.ulp(x) and x>0
    # Hold the level distribution fixed in the rate comparison.
    a *= ground/x
    # Reconstruct the two net transitions. The network separately
    # multiplies and divides by the helium density. Allow rounding
    # in the products, complement, two differences and normalization.
    for f,g,net,scale in ((s*(1-x-y),a*x,u+v,abs(u)),(t*x,b*y,v,0)):
        assert abs(f-g-net) <= 12*math.ulp(max(f,g,scale,abs(v)))
    # The stationary chain is proportional to (a*b, s*b, s*t).
    norm = a*b+s*b+s*t
    assert 0 < norm < math.inf
    return s*b/norm,s*t/norm


def survey(run,prefix,table,trial=None):
    data = rows(table)
    start,stop = [int(r["step"]) for r in (data[0],data[-1])]
    pinned_provenance(run,prefix/"prefix.sha256",range(start,(start if trial else stop)+1))
    log = rows(trial/"sequence.csv" if trial else prefix/"solver.csv")
    times = {int(r["step"]):float(r["dt_s"]) for r in log}
    previous = None
    for i,(step,g) in enumerate(groupby(data,key=lambda r:int(r["step"])),start):
        assert i==step
        file = trial/f"trial-{i}.h5" if trial else run/"ck"/f"ck_{i:09d}.h5"
        _,_,state = read(file)
        group = list(g)
        assert len(group)==len(state["T"])
        assert all(int(r["k"])==k and float(r["dt"])==times[i] for k,r in enumerate(group,1))
        estimates = [sample(r,state) for r in group]
        peak = max(range(len(group)),key=lambda k:abs(estimates[k][0]-state["x_chem_3"][k]))
        x,y = estimates[0]
        yield dict(group[0],stationary_plus=x,stationary_pp=y,
                   same_plus="" if previous is None else int(previous==state["x_chem_3"][0]),
                   max_gap_shell=peak+1,peak_plus_gap=abs(estimates[peak][0]-state["x_chem_3"][peak]))
        previous=state["x_chem_3"][0]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data=list(survey(*map(Path,sys.argv[1:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
