"""Measure shock location, width and downstream errors in the cold spherical Noh limit."""
from itertools import groupby
from math import fsum
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import save

RHO, SPEED = 1e-10, 1e6
POST_T = 1.6735575e-24*SPEED**2/(3*1.380649e-16)


def crossing(radii,infall,target):
    # Outermost increasing crossing excludes small oscillations behind the front.
    for i in reversed(range(1,len(radii))):
        a,b=infall[i-1:i+1]
        if a<=target<b:
            return radii[i-1]+(radii[i]-radii[i-1])*(target-a)/(b-a)
    raise ValueError("No shock crossing")


def measure(points):
    s=points[0]
    p,nt=int(s["parts"]),int(s["nt"])
    check(len(points)==30*p and s["time"]==3*s["ref"]/SPEED,"Wrong final mesh or time")
    r=[0.]
    u=[0.]
    plateau=[]
    deviation=[]
    for i,a in enumerate(points,1):
        left=0. if i==1 else points[i-2]["r"]
        check(a["k"]==i and a["rin"]==left,"Noncontiguous mesh")
        check(a["r"]>a["rin"] and a["density"]>0 and a["temperature"]>0 and
              all(a[key]==s[key] for key in ("parts","nt","count","ref","time")),"Invalid state")
        x,y=r[-1],a["r"]/s["ref"]
        r.append(y)
        u.append(-a["velocity"]/SPEED)
        density=a["density"]/(64*RHO)
        temp=a["temperature"]/POST_T
        # The Titan Noh test compares the plateau at 0.3 to 0.85 shock
        # radii. Intersect volumes so each mesh samples the same region.
        vol=min(y,.85)**3-max(x,.30)**3
        if vol>0:
            plateau.append((vol,density,temp))
        if y<=1:
            deviation.append((y**3-x**3)*abs(density-1))
    check(r[18*p]==1. and r[-1]>4.,"Shock should coincide with the reference face")
    volume=fsum(v for v,_,_ in plateau)
    x10,x50,x90=[crossing(r,u,t) for t in (.1,.5,.9)]
    check(0<x10<x50<x90<r[-1],"Unordered velocity transitions")
    return dict(parts=p,nt=nt,steps=int(s["count"]),r10=x10,r50=x50,r90=x90,width=x90-x10,
                rho_plateau=fsum(v*d for v,d,_ in plateau)/volume,
                T_plateau=fsum(v*t for v,_,t in plateau)/volume,rho_l1=fsum(deviation),
                rho_c=s["density"]/(64*RHO),T_c=s["temperature"]/POST_T)


def report(path,out):
    data=[measure(list(group)) for _,group in groupby(rows(path),lambda s:(s["parts"],s["nt"]))]
    check([(s["parts"],s["nt"]) for s in data]==[(p,f*p) for p in (1,2,4,8) for f in (240,480)],
          "Incomplete mesh or timestep comparison")
    save(out,data)


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
