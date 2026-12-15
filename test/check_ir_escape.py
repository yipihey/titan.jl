"""Trace the effect of the inherited half-chord profile at the distant outer boundary."""
from decimal import Decimal as D, localcontext
import math
from pathlib import Path
import sys

from check_radiation_trace import B, rows, save
from cloud_ir_balance import C_LIGHT
from cloud_ir_chords import chords, stages


def weights(x):
    if not x:
        return D(1),D(1)/2,D(1)/2
    e=(-x).exp()
    w=(1-e)/x
    return w,(1-w)/x,(w-e)/(x*w)


def exact(rows,old,seconds,kind):
    """At light travel distance less than a final segment, only its old
    profile and local source contribute. Work in excess intensity units.
    """
    r=[0.]+[x["r"] for x in rows]
    n=len(rows)
    half=len(old)//2
    bath=D(rows[0]["bath"])
    for j in range(n):
        (area,lengths),=chords(r,j,0)
        idx=j*n-j*(j-1)//2+n-1-j+half
        # The tangent annulus reaches the last outward segment from
        # the inward segment of the same shell.
        prev=idx-1 if j<n-1 else idx-half
        L=D(lengths[-1])
        P=D(lengths[-2]) if j<n-1 else L
        x=L*D(rows[-1]["chi"])
        Q=L*D(rows[-1]["emit"])
        prior=rows[-2] if j<n-1 else rows[-1]
        z=P*D(prior["chi"])
        U=P*D(prior["emit"])
        w,v,H=weights(x)
        wp,_,Hp=weights(z)
        M=D(old[idx])
        assert M+bath>=0
        if kind=="constant":
            shape=x*M
        elif kind=="shape":
            shape=min(Q,(M+w*bath)/v)
        else:
            assert kind=="fit"
            upstream=(-z).exp()*D(old[prev])/wp+Hp*U
            rate=(w*upstream+v*Q-M)/(L*v+w*P*Hp)
            slope=Q-L*rate
            lower=-(-x).exp()*(M+bath)/(w*H)-x*bath
            shape=min(max(slope,lower),(M+w*bath)/v)
        face=(-x).exp()*M/w+H*shape
        f=D(C_LIGHT)*D(seconds)/L
        assert 0<f<1
        average=face+(Q-shape)*f*weights(x*f)[1]
        yield dict(kind=kind,annulus=j+1,area=area,light_s=float(L/D(C_LIGHT)),
                   fraction=float(f),mean=float(M),edge=float(face),average=float(average),
                   energy=float(average*D(area)*D(seconds)*D(C_LIGHT)))


def coupled(folder,n):
    trace=folder/f"bins-{n}"
    steps=rows(trace/"sequence.csv")
    assert len(steps)==n
    duration=math.fsum(float(x["dt_s"]) for x in steps)
    work=math.fsum(float(x["flux_work"]) for x in steps)
    powers=[]
    for i,data,old in stages(trace):
        x=data[-1]
        assert i==len(powers)+1 and x["theta"]==(.5 if i%2 else 1.)
        powers.append(C_LIGHT*x["lab_c"]*x["dt"]*((1+B) if i%2 else 1.))
    assert len(powers)==2*n
    return duration,work,math.fsum(powers)


def check(folders,out):
    first=folders["constant"]/"bins-8"
    _,fixed,initial=next(stages(first))
    raw=(first/"old-1.bin").read_bytes()
    rings=[]
    ledger=[]
    for n in [1,2,4,8]:
        duration,baseline,ref=coupled(folders["constant"],n)
        for kind,path in folders.items():
            assert (path/f"bins-{n}/old-1.bin").read_bytes()==raw
            dt,work,ir=coupled(path,n)
            assert duration==dt
            if n==1:
                rings.extend(exact(fixed,initial,dt,kind))
            predicted=math.fsum(x["energy"] for x in rings if x["kind"]==kind)
            ledger.append(dict(steps=n,method=kind,work=work,ir=ir,ir_delta=ir-ref,
                               other_delta=math.fsum((work,-baseline,ref,-ir)),
                               frozen=predicted,relative=(ir-predicted)/predicted))
    save(out/"rings.csv",rings)
    save(out/"surface.csv",ledger)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise RuntimeError("Expected CONSTANT SHAPE FIT OUT with assertions")
    with localcontext() as ctx:
        ctx.prec=70
        check(dict(zip(("constant","shape","fit"),map(Path,sys.argv[1:4]),strict=True)),Path(sys.argv[4]))
