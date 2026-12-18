"""Surface flux of prescribed signed IR sources on the past light cone."""
from itertools import groupby
from math import exp, fsum, sqrt, ulp
from pathlib import Path
import sys

from check_hot_background import C, YEAR
from cloud_ir_chords import mean_height
from cloud_ir_retarded import attenuated
from cloud_ledger_balance import rows, consistent
from cloud_spectrum import check
from compare_projection_window import records, save
from ir_static_reference import quadrature


def load(path,medium,survey,pin):
    times,fields = [],[]
    for step,g in groupby(rows(path),key=lambda x:x["step"]):
        data = list(g)
        t = data[0]["time_s"],data[0]["time_lo_s"]
        ref = survey[int(step)]
        check(int(ref["step"])==step and t==(float(ref["time_s"]),float(ref["time_lo_s"]))
              and pin[f"ck/ck_{int(step):09d}.h5"]==ref["sha256"],"Wrong Run 100 endpoint")
        for d,m in zip(data,medium,strict=True):
            check((d["time_s"],d["time_lo_s"])==t and d["chi"]>0 and d["q"]>=0 and
                  all(d[k]==m[k] for k in ("k","r","bath")), "Changed mesh or clock")
        times.append(t)
        fields.append([(d["chi"],d["q"]) for d in data])
    check(step==1021 and fields[-1]==[(m["chi"],m["q"]) for m in medium],
          "Endpoint mismatch with stationary calculation")
    clock = [C*fsum((*times[-1],-a,-b)) for a,b in reversed(times)]
    check(clock[0]==0 and all(b>a for a,b in zip(clock,clock[1:])) and
          clock[-1]>2*medium[-1]["r"],"Need at least one full diameter of history")
    return clock,fields[::-1]


def paths(r,order):
    if order==0:
        # Same volume/area chords as Titan, integrated in continuous time.
        for i,(a,b) in enumerate(zip(r,r[1:])):
            heights = [0.]+[mean_height(a,b,R) for R in r[i+1:]]
            half = [(i+j,y-x) for j,(x,y) in enumerate(zip(heights,heights[1:]))]
            yield (C/4)*((b-a)*(b+a)/r[-1]**2),half[::-1]+half
        return
    points = list(quadrature(order))
    for i in range(len(r)-1):
        b = r[i+1]
        area = (b-r[i])*(b+r[i])
        for t,w in points:
            z = sqrt(area)*t
            half = [(i,z)]
            for k in range(i+1,len(r)-1):
                h = sqrt((r[k+1]-b)*(r[k+1]+b)+area*t*t)
                half.append((k,(r[k+1]-r[k])*(r[k+1]+r[k])/(h+z)))
                z = h
            yield (C/2)*w*t*(area/r[-1]**2),half[::-1]+half


def sweep(r,clock,fields,order,mode):
    """Follow chords from the observer. Clock entries are c times lookback.
    Split at every time and material boundary. Each interval has constant
    extinction and a linear source, integrated analytically along the ray.
    """
    terms = [[] for _ in r[1:]]
    for weight,path in paths(r,order):
        j = 0
        depth = distance = 0.
        for k,length in path:
            value = 0.
            while length>0:
                gap = clock[j+1]-distance
                width = min(gap,length)
                x,q = fields[j][k]
                y,p = fields[j+1][k]
                if mode in ("linear","lower","upper"):
                    span = clock[j+1]-clock[j]
                    a,b = (distance-clock[j])/span,1-(gap-width)/span
                    first,last = (1-a)*x+a*y,(1-b)*x+b*y
                    # On this history all signed sources are nonnegative.
                    # More extinction can only lower the integral.
                    chi = (first+last)/2 if mode=="linear" else (
                        max(first,last) if mode=="lower" else min(first,last))
                    near,far = (1-a)*q+a*p,(1-b)*q+b*p
                elif mode=="recent":
                    chi,near,far = x,q,q
                elif mode=="earlier":
                    chi,near,far = y,p,p
                else:
                    raise ValueError(mode)
                value += exp(-depth)*attenuated(width,chi,near,far)
                depth += width*chi
                length -= width
                if width==gap:
                    j += 1
                    distance = clock[j]
                else:
                    distance += width
            terms[k].append(weight*value)
    return [fsum(v) for v in terms]


def controls():
    # Unit sphere with q(s)=1+s on the past light cone, chi=0. Integrate
    # 2 mu times (2 mu + 2 mu^2) from 0 to 1, in units c/4.
    r = [0.,.25,.5,1.]
    clock = [0.,.25,1.,1.5,3.]
    ramp = [[(0.,1+x)]*3 for x in clock]
    value = fsum(sweep(r,clock,ramp,8,"linear"))*4/C
    consistent(value,7/3,7/3,32)
    # Only the near half unit emits. Chords shorter than that turn at
    # mu < 1/4. The analytic result for length d is d - d^3/12.
    r = [0.,sqrt(1-1/16),1.]
    pulse = [[(0.,v)]*2 for v in (1.,0.,0.)]
    value = fsum(sweep(r,[0.,.5,3.],pulse,16,"recent"))*4/C
    consistent(value,.5-.5**3/12,1.,32)


def report(path,parent,out):
    controls()
    medium = list(rows(path/"medium.csv"))
    r = [0.]+[d["r"] for d in medium]
    survey = list(records(path/"run100.csv"))
    pin = {file:digest for digest,file in map(str.split,(path/"prefix.sha256").read_text().splitlines())}
    clock,fields = load(path/"history.csv",medium,survey,pin)
    totals,shells = [],[]
    def record(label,n,grid,data,mode):
        values = sweep(r,grid,data,n,mode)
        totals.append(dict(model=label,order=n,net=fsum(values),through32=fsum(values[:32]),
                           through50=fsum(values[:50]),outer=values[-1]))
        for k,v in enumerate(values,1):
            shells.append(dict(model=label,order=n,k=k,r_cm=r[k],
                        earliest_yr=(r[-1]-r[k])/C/YEAR,flux=v))
        return values
    steady = record("steady",32,[0.,clock[-1]],[fields[0]]*2,"recent")
    expected = list(rows(parent/"reference.csv"))[-1]
    check(expected["order"]==128 and expected["face"]==len(r),"Missing stationary reference")
    consistent(fsum(steady),expected["flux"],fsum(map(abs,steady)),32*len(steady))
    for mode in ("recent","earlier"):
        record(mode,16,clock,fields,mode)
    record("coarse",16,clock[::2],fields[::2],"linear")
    disk = fsum(record("annular",0,clock,fields,"linear"))
    for n in (8,16,32):
        ref = fsum(record("linear",n,clock,fields,"linear"))
    lo = fsum(record("lower",32,clock,fields,"lower"))
    hi = fsum(record("upper",32,clock,fields,"upper"))
    check(lo<=ref<=hi,"Inconsistent extinction bounds")
    live = float(survey[1021]["net"])
    comparisons = []
    for s,(p,n) in zip(rows(path/"sweep.csv"),((p,n) for p in (1,4,16,64) for n in (1,2,4)),strict=True):
        check(s["pieces"]==p and s["steps"]==n and s["flux"]-s["cut"]==s["early_leak"],
              "Wrong prescribed sweep")
        comparisons.append(dict(pieces=p,steps=n,reference=ref,disk=disk,live=live,
                                delta_ref=s["flux"]/ref-1,delta_disk=s["flux"]/disk-1,
                                delta_live=s["flux"]/live-1,leak_ratio=s["early_leak"]/ref))
    out.mkdir()
    save(out/"differences.csv",comparisons)
    save(out/"escape.csv",totals)
    save(out/"shells.csv",shells)


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
