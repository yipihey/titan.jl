"""Measure the LW stopping test and inner motion on audited binary records."""
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

from check_ion_clock import save
from check_ion_mesh import GRIDS, subdivisions
from clock_profiles import FrontBundle, SHELL
from cloud_prefix import valid_advance
from report_ion_mesh import differences, parent_values


def require_endpoint(clock,target,remaining_bytes):
    if clock!=(target,0.) or remaining_bytes:
        raise ValueError("Expected the exact common endpoint with no later records")


def measure(bundle,route,name,cut,*,endpoint=False):
    header=bundle.headers[route]
    data=memoryview(bundle.read(route))
    stride=bundle.strides[route]
    history=struct.Struct("<"+"d"*len(bundle.history))
    shell=struct.Struct("<"+"d"*len(SHELL))
    parts=GRIDS[name][0]
    graded=name=="g8"
    indices=[]
    for k in range(1,11):
        indices.append((indices[-1] if indices else 0)+subdivisions(k,parts,graded))
    def cell(offset,j):
        return dict(zip(SHELL,shell.unpack_from(data,offset+history.size+(j-1)*shell.size)))
    def parent(offset):
        rows=[dict(zip(SHELL,row)) for row in shell.iter_unpack(data[offset+history.size:offset+stride])]
        return list(parent_values(rows,parts,graded=graded))

    steps=[]
    faces=[[] for _ in indices]
    zones=(stride-history.size)//shell.size
    losses=[[] for _ in range(zones)]
    exchange=[[] for _ in range(zones)]
    cool=[[] for _ in range(zones)]
    previous=(0.,0.)
    for offset in range(0,len(data),stride):
        s=dict(zip(bundle.history,history.unpack_from(data,offset)))
        now=s["time"],s["time_lo"]
        assert s["step"]==len(steps)+1 and valid_advance(previous,now,s["dt"])
        assert 0<=s["lw_alone"]<=s["lw_largest"]<=s["work"]
        assert 0<=s["retry_lw_alone"]<=s["retry_above"]
        steps.append(s)
        if now<=(cut,0.):
            for i in range(zones):
                c=cell(offset,i+1)
                assert c["forward"]>=0 and min(c["rho"],c["pressure"])>0
                losses[i].append(c["forward"])
                if 10<=c["T"]<=1.e4:
                    cool[i].append(c["forward"])
                # Use endpoint P/rho throughout, including the first sample.
                exchange[i].append(abs(c["group3"])*c["rho"]/c["pressure"])
            for series,j in zip(faces,indices):
                row=cell(offset,j)
                series.append((row["u"],len(steps),row["mass"],row["viscosity"]))
        if now>=(cut,0.):
            break
        previous=now
    else:
        raise ValueError(f"{name} has not reached {cut} s")
    if len(steps)<2:
        raise ValueError("Missing lower sample")
    if endpoint:
        require_endpoint(now,cut,len(data)-offset-stride)
    digest=hashlib.sha256(header)
    digest.update(data[:offset+stride])
    totals={key:int(math.fsum(s[key] for s in steps))
            for key in ("work","lw_largest","lw_alone","retry_above","retry_lw_alone")}
    effort=dict(case=name,count=len(steps),low=previous[0],high=now[0],
                rejected=int(sum(s["attempt"]-1 for s in steps)),**totals,
                forward=max(map(math.fsum,losses)),in_range=max(map(math.fsum,cool)),
                exchange=max(map(math.fsum,exchange)),
                max_step=max(map(max,exchange)),
                sha256=digest.hexdigest())
    peaks=[]
    for k,series in enumerate(faces,1):
        u,n,m,_=max(series,key=lambda x:x[0])
        assert all(x[2]==m for x in series)
        peaks.append(dict(case=name,k=k,mass=m,step=n,time=steps[n-1]["time"],u_max=u,
                          u_min=min(series)[0],positive=sum(x[0]>0 for x in series),
                          first_out=next((x[1] for x in series if x[0]>0),None),
                          central_heat=math.fsum(x[3] for x in series) if k==1 else None))
    return effort,peaks,(parent(offset-stride),parent(offset))


def study(view,cut,out):
    bundle=FrontBundle.open(view)
    endpoint=cut is None
    if endpoint:
        cut=json.loads(bundle.meta)["target"]
    efforts,peaks,brackets=[],[],{}
    for route,name in zip(bundle.headers,bundle.cases,strict=True):
        cost,inner,brackets[name]=measure(bundle,route,name,cut,endpoint=endpoint)
        efforts.append(cost)
        peaks.extend(inner)
    pairs=[("t8","g8"),("t8","m8"),("m4","m8")]
    worst,rms=zip(*differences(brackets,pairs),strict=True)
    out.mkdir()
    for name,rows in (("steps",efforts),("inner",peaks),("rms",rms)):
        save(out/(name+".csv"),rows)
    if endpoint:
        save(out/"worst.csv",worst)
        save(out/"profiles.csv",[dict(case=name,**row) for name,(_,last) in brackets.items()
                                 for row in last])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected FRONT_VIEW TIME_SECONDS|endpoint NEW_DIRECTORY with assertions enabled")
    study(Path(sys.argv[1]),None if sys.argv[2]=="endpoint" else float(sys.argv[2]),Path(sys.argv[3]))
