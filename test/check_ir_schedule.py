"""Formal IR flux after a prescribed interval, with no intermediate projection."""
from decimal import Decimal as D, localcontext
import math
from pathlib import Path
import sys

from check_exchange_install import records, require, save
from cloud_ray_balance import history, weights
from compare_cloud_states import read

C=D(29979245800)


def attenuation(chi,distance):
    """Transmission and effective emitting length."""
    if not chi:
        return D(1),distance
    t=(-chi*distance).exp()
    return t,(1-t)/chi


def initial_profile(mean,bath,chi,q,length):
    """Return the incident value and allowed emission in excess units."""
    _,effective=attenuation(chi,length)
    w=effective/length
    ramp=(1-w)/chi if chi else length/2
    source=min(q+chi*bath,(mean+bath)/ramp)
    incident=(mean+bath-ramp*source)/w
    return incident-bath,source-chi*bath


def profile(mean,bath,chi,q,length,position):
    """Infer the initial intensity at the foot from its half-chord average."""
    incident,source=initial_profile(mean,bath,chi,q,length)
    t,v=attenuation(chi,position)
    return t*incident+v*source


def backtrack(ray,face,distance,bath):
    """Integrate toward an interface from its past light cone.

    ray lists segments in propagation order. Each segment has a
    direction-specific old mean and a time-independent medium.
    The upstream exterior has zero intensity relative to the bath.
    """
    transmission=D(1)
    emitted=D(0)
    for i in range(face-1,-1,-1):
        length,chi,q,mean,t,v=ray[i]
        if distance<length:
            t,v=attenuation(chi,distance)
            emitted+=transmission*v*q
            transmission*=t
            shape=profile(mean,bath,chi,q,length,length-distance)
            return emitted+transmission*mean,emitted+transmission*shape
        emitted+=transmission*v*q
        transmission*=t
        distance-=length
    return emitted,emitted


def reference(medium,columns,distance,integrate=backtrack):
    n=len(medium)
    r=[D(0)]+[s["r"] for s in medium]
    bath=medium[0]["bath"]
    grid=weights(r)
    flux=[[D(0)]*3 for _ in range(n)]
    for j in range(n):
        area=r[j+1]**2-r[j]**2
        ray=[]
        steady=[D(0)]
        for d,order in enumerate((range(n-1,j-1,-1),range(j,n))):
            for k in order:
                i,volume=grid[k][j]
                length=4*volume*(r[k+1]**3-r[k]**3)/(3*area)
                chi,q=medium[k]["chi"],medium[k]["q"]
                mean=columns[d][i]+columns[d+2][i]
                t,v=attenuation(chi,length)
                ray.append((length,chi,q,mean,t,v))
                steady.append(steady[-1]*t+v*q)
        for k in range(j,n):
            for face,sign in ((n-1-k,-1),(n-j+k-j+1,1)):
                values=(*integrate(ray,face,distance,bath),steady[face])
                for i,val in enumerate(values):
                    flux[k][i]+=sign*area*val
    return [tuple(float(x*C/(4*r[k+1]**2)) for x in row) for k,row in enumerate(flux)]


def trace(root,frozen,integrate=backtrack):
    start=root/"to270/direct/bins-1/step-246.h5"
    _,a,st=read(start,precise=True)
    _,b,_=read(root/"to270/window/ck/ck_000000270.h5",precise=True)
    distance=C*((D(b[0])-D(a[0]))+(D(b[1])-D(a[1])))
    medium=[{k:D(float(v)) for k,v in row.items()} for row in records(frozen/"medium.csv")]
    require([m["k"] for m in medium]==list(range(1,102)) and
            [float(m["r"]) for m in medium]==st["r"][1:] and
            [float(m["flux"]) for m in medium]==st["F_1"][1:] and
            all(m["chi"]>0 and m["bath"]==medium[0]["bath"] and 0<=m["tie"]<=1 for m in medium),
            "Changed medium or entry state")
    exact=reference(medium,history(start,len(medium)),distance,integrate)
    return [dict(face=k,tie=float(m["tie"]),constant=c,shape=s,steady=q,
                 steady_julia=float(m["steady"])) for k,(m,(c,s,q)) in
            enumerate(zip(medium,exact,strict=True),1)]


def differences(a,b):
    delta=[abs(x-y) for x,y in zip(a,b,strict=True)]
    return max(delta),delta.index(max(delta))+1


def refinement(root,frozen,data):
    tables={}
    for name in ("direct","matched","both"):
        path=root/"match270" if name=="matched" else root/"to270"/name
        tables[name]=float(records(path/"bins-1/steps.csv")[-1]["dt_s"])
    samples=iter(records(frozen/"history.csv"))
    by_key={}
    for name,last_dt in tables.items():
        for method in ("constant","shape"):
            for bins in (1,2,4,8,16,32):
                flux=[]
                for k in range(1,len(data)+1):
                    s=next(samples)
                    require((s["schedule"],s["method"],int(s["bins"]),int(s["k"]))==(name,method,bins,k)
                            and float(s["dt"])==last_dt/bins,"Incorrect sweep or last duration")
                    energy,inward,outward,low,f=(float(s[key]) for key in ("energy","inward","outward","low","flux"))
                    # At most k annuli contribute to either hemisphere.
                    require(all(map(math.isfinite,(energy,inward,outward,low,f))) and min(inward,outward,low)>=0
                            and abs(inward+outward-energy)<=2*k*math.ulp(energy),"Invalid angular integral")
                    flux.append(f)
                by_key[name,method,bins]=flux
    require(next(samples,None) is None,"Trailing samples")
    for method in ("constant","shape"):
        reference_flux=[s[method] for s in data]
        for bins in (1,2,4,8,16,32):
            a,b,c=(by_key[name,method,bins] for name in tables)
            row=dict(method=method,bins=bins)
            for key,x,y in (("direct",a,reference_flux),("matched",b,reference_flux),
                            ("both",c,reference_flux),("spread",a,b),("split",b,c)):
                row[key],row[key+"_face"]=differences(x,y)
                row[key+"_31"]=x[30]-y[30]
            yield row


if __name__=="__main__":
    root,frozen,out=map(Path,sys.argv[1:])
    with localcontext() as context:
        context.prec=64
        data=trace(root,frozen)
        context.prec=80
        require(data==trace(root,frozen),"Reference precision changed rounded result")
    grid=list(refinement(root,frozen,data))
    out.mkdir()
    save(out/"reference.csv",data)
    save(out/"refinement.csv",grid)
