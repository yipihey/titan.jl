"""Offline reconstruction tests for density transport and gravitational work."""
from itertools import pairwise
from math import copysign, exp, expm1, fsum, log
from pathlib import Path
import sys
import tomllib

from check_formation_transport import profiles, central_mean
from check_formation_work import gravity_work, weights, integrate
from check_ir_mass import face_density
from cloud_chemistry import M_H
from cloud_common_time import time
from compare_projection_window import save


def moments(a,b):
    """Spherical volume means of x and x², with x=(r-a)/(b-a)."""
    w=b-a
    den=a*a+a*w+w*w/3
    return ((a*a/2+2*a*w/3+w*w/4)/den,
            (a*a/3+a*w/2+w*w/5)/den)


def polynomial(d,r,i,quadratic):
    """Mean plus s(x-<x>) + q(x²-<x²>), x in [0,1] on the donor."""
    if i==0 or i==len(d)-1:
        return 0.,0.
    left,right=d[i]-d[i-1],d[i+1]-d[i]
    if not ((left>0 and right>0) or (left<0 and right<0)):
        return 0.,0.
    a,b=r[i:i+2]
    x,y=moments(a,b)
    def neighbour(j):
        lo,hi=r[j:j+2]
        t,u=moments(lo,hi)
        z,w=(lo-a)/(b-a),(hi-lo)/(b-a)
        return z+w*t-x,z*z+2*z*w*t+w*w*u-y
    xl,yl=neighbour(i-1)
    xr,yr=neighbour(i+1)
    # Harmonic slope, limited to keep both faces between neighbouring means.
    l,h=-left/xl,right/xr
    linear=copysign(min(abs(2*l*h/(l+h)),abs(left)/x,abs(right)/(1-x)),left)
    if not quadratic:
        return linear,0.
    # Through three shell means. Blend toward the bounded line only as
    # far as required to avoid new extrema inside and outside this cell.
    q=(h-l)/(yr/xr-yl/xl)
    s=l-q*yl/xl
    direction=copysign(1.,left)
    def bounds(v,c):
        return (v,v+2*c,left-v*x-c*y,right-v*(1-x)-c*(1-y))
    fraction=1.
    for base,trial in zip(bounds(linear,0.),bounds(s,q),strict=True):
        if direction*trial<0:
            fraction=min(fraction,base/(base-trial) if direction*base>0 else 0.)
    return linear+fraction*(s-linear),fraction*q


def density(d,r,v,j,quadratic):
    i=j-1 if v>=0 else j
    x,y=moments(r[i],r[i+1])
    s,q=polynomial(d,r,i,quadratic)
    edge=j-i
    return d[i]+s*(edge-x)+q*(edge-y)


def centroid(d,centres,r,v,j):
    return density(d,r,v,j,False)


def parabola(d,centres,r,v,j):
    return density(d,r,v,j,True)


def inverse_area(d,centres,r,v,j):
    i=j-1 if v>=0 else j
    if i==0 or i==len(d)-1:
        return d[i]
    def mean(k):
        a,b=r[k:k+2]
        return -3/(a*a+a*b+b*b)
    low,high=-1/r[i]**2,-1/r[i+1]**2
    x=mean(i)
    left,right=d[i]-d[i-1],d[i+1]-d[i]
    if not ((left>0 and right>0) or (left<0 and right<0)):
        return d[i]
    a,b=left/(x-mean(i-1)),right/(mean(i+1)-x)
    slope=copysign(min(abs(2*a*(b/(a+b))),abs(left)/(x-low),abs(right)/(high-x)),left)
    return d[i]+slope*((low if j==i else high)-x)


SCHEMES=(face_density,centroid,parabola,inverse_area)


def shell_sum(faces):
    return fsum(q.correction for q in faces)


def flux_distance(a,b):
    return fsum(abs(x.rate-y.rate) for x,y in zip(a,b,strict=True))


def comparison(root,n):
    base=root/f"cloud{n}"
    halo=tomllib.loads((base/"boundary.toml").read_text())["ext_halo"]
    X=tomllib.loads((base/"config.toml").read_text())["microphysics"]["x_primordial"]
    data=[]
    count=34 if n==101 else 68
    for x,cells in profiles(root,root/"onset.csv",n):
        samples={}
        for method in SCHEMES:
            full=list(gravity_work(cells,halo,count,reconstruct=method))
            if method==face_density:
                original=full[1::2]
            work=dict(gravity=shell_sum(full),gross=fsum(abs(q.correction) for q in full))
            if n==137:
                merged=list(gravity_work(cells,halo,34,2,reconstruct=method))
                work.update(projected=shell_sum(merged),
                            denominator=fsum(abs(q.rate) for q in original),
                            vs_original=flux_distance(merged,original),
                            vs_self=flux_distance(merged,full[1::2]))
            samples[method.__name__]=work
        data.append(dict(time=time(x),rho=central_mean(cells),values=samples))
    if any(a["rho"]>=b["rho"] or a["time"]>=b["time"] for a,b in pairwise(data)):
        raise ValueError("Expected increasing density and age")
    for lo,hi in pairwise((1e20*M_H/X,1e21*M_H/X,1e-2)):
        parts=list(weights(data,lo,hi))
        for method,work in samples.items():
            values={key:integrate(data,parts,[s["values"][method][key] for s in data])[0]
                    for key in work}
            if n==137:
                for name in ("vs_original","vs_self"):
                    values[name]/=values["denominator"]
            for key in ("projected","denominator","vs_original","vs_self"):
                values.setdefault(key,None)
            yield dict(nz=n,lo=lo,hi=hi,method=method,**values)


def analytic():
    # Unit face, unit exact density and piecewise exact shell masses.
    for p in (0.,1.5,2.,2.5,3.,4.):
        for bins in (1,2,4,8,16):
            r=[exp(i*log(1.294824)/bins) for i in range(-2,3)]
            centres=[(a+b)/2 for a,b in pairwise(r)]
            d=[]
            for a,b in pairwise(r):
                w=log(b/a)
                integral=w if p==3 else expm1((3-p)*w)/(3-p)
                d.append(3*a**(-p)*integral/expm1(3*w))
            for method in SCHEMES:
                for direction in (-1,1):
                    error=method(d,centres,r,direction,2)-1
                    yield dict(exponent=p,bins=bins,direction=direction,
                               method=method.__name__,error=error)


if __name__=="__main__":
    root,out=map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"analytic.csv",analytic())
    save(out/"work.csv",list(comparison(root,101))+list(comparison(root,137)))
