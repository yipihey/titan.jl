"""Reconstruct shell IR energy directly from stored half-chord intensities."""
import csv
import math
import sys
import re
import subprocess
import tomllib
from pathlib import Path

from compare import rows
from profiles import checkpoint

C = 2.99792458e10
LSUN = 3.828e33
N = 209
BATH = 4*5.670374419e-5/C*54.5**4


def weights(r, k):
    """One hemisphere, shell and impact ring indices starting at zero."""
    # Integrate the projected annulus through two concentric spheres.
    # Factor z1^3-z2^3 to retain precision on nearly radial rays.
    def volume(radius, a, b):
        x = math.sqrt((radius-a)*(radius+a))
        y = math.sqrt((radius-b)*(radius+b))
        return (b-a)*(b+a)*(x*x+x*y+y*y)/(x+y)
    ri, ro = r[k:k+2]
    denom = 2*(ro-ri)*(ro*ro+ri*ro+ri*ri)
    for j in range(k+1):
        a,b = r[j:j+2]
        inner = volume(ri,a,b) if j<k else 0.
        yield (volume(ro,a,b)-inner)/denom


def directions(history, n, k, w, bath):
    count = n*(n+1)//2
    if len(history)!=4*count:
        raise ValueError("expected one ring per shell")
    for j,weight in enumerate(w):
        idx = j*n-j*(j+1)//2+k
        for side in (0,1):
            value = math.fsum((bath,history[idx+side*count],history[idx+(side+2)*count]))
            if not math.isfinite(value) or value<0:
                raise ValueError("invalid total intensity")
            yield weight*value


def trace(root, first, last):
    cfg = tomllib.loads((root/"config.toml").read_text())["radiation"]
    # The first group extends to 161 kT at this bath temperature.
    if cfg["edges_ev"][0]!=0.7551 or cfg["t_cmb"]!=54.5:
        raise ValueError("unexpected bath")
    bath = BATH
    errors = {int(r["step"]):r for r in rows(root/"step_errors.csv")
              if r["accepted"]=="true" and first<int(r["step"])<=last}
    if set(errors)!=set(range(first+1,last+1)):
        raise ValueError("incomplete error history")
    elapsed = 0.
    for step in range(first,last+1):
        _,(r,t,x,e,f,h) = checkpoint(root,step,N,("r","T","x_chem","E","F","ir_history"))
        if step==first:
            grid=r
            shell_weights={int(v["k"])-1:list(weights(r,int(v["k"])-1)) for v in errors.values()}
        else:
            err=errors[step]
            elapsed+=float(err["dt_s"])
        if r!=grid or len(x)!=6*N:
            raise ValueError("unexpected mesh or species")
        if step!=first:
            k=int(err["k"])-1
            w=shell_weights[k]
            values=list(directions(h,N,k,w,bath))
            before=directions(previous,N,k,w,bath)
            delta=[v-u for v,u in zip(values,before,strict=True)]
            j=max(range(len(delta)),key=lambda i: abs(delta[i]))
            if (err["family"],err["component"])!=("E","1") or e[6*k]!=float(err["after"]):
                raise ValueError("unexpected limiter or state")
            yield dict(step=step,elapsed_s=elapsed,dt_s=err["dt_s"],shell=k+1,
                       crossing_s=(r[k+1]-r[k])/C,E=e[6*k],angular=math.fsum(values),
                       dE=e[6*k]-float(err["before"]),inward=math.fsum(delta[::2]),
                       outward=math.fsum(delta[1::2]),ring=j//2+1,side=j%2,
                       dominant=delta[j],T=t[k],dT=t[k]-old_t[k],xH2=x[6*k+1],
                       dxH2=x[6*k+1]-old_x[6*k+1],T133=t[132],
                       L130=4*math.pi*r[130]**2*f[6*130]/LSUN)
        previous=h
        old_t,old_x=t,x


def refinement(root, trial):
    _,(r,e0,f0,h0)=checkpoint(root,7214,N,("r","E","F","ir_history"))
    steps=list(rows(trial/"steps.csv"))
    endpoints=[]
    for n in (1,2):
        subset=[r for r in steps if int(r["n"])==n and r["correct"]=="true"]
        if len(subset)!=n:
            raise ValueError("missing replay step")
        endpoints.append((subset[-1]["time"],subset[-1]["time_lo"]))
        if endpoints[0]!=endpoints[-1]:
            raise ValueError("unmatched clocks")
        raw=subprocess.check_output(["h5dump","-y","-m","%.17g","-d","/state/E",
             "-d","/state/F","-d","/state/ir_history",trial/f"n{n}-true.h5"],text=True)
        e,f,h=[list(map(float,b.replace(","," ").split())) for b in re.findall(r"DATA \{([^}]+)\}",raw)]
        if e[6*130]!=float(subset[-1]["E131"]):
            raise ValueError("wrong endpoint")
        for k in range(128,133):
            def power(flux,i):
                return 4*math.pi*r[i]**2*flux[6*i]/LSUN
            w=list(weights(r,k))
            def outward(history):
                return list(directions(history,N,k,w,BATH))[1::2]
            delta=[v-u for v,u in zip(outward(h),outward(h0),strict=True)]
            yield dict(steps=n,shell=k+1,dE=e[6*k]-e0[6*k],
                       change_erg=(e[6*k]-e0[6*k])*4*math.pi/3*(r[k+1]**3-r[k]**3),
                       outward=math.fsum(delta),
                       ring129=delta[128],L_before=power(f0,k+1),L_after=power(f,k+1))


if __name__=="__main__":
    root=Path(sys.argv[1])
    result=list(trace(root,7214,7243) if len(sys.argv)==2 else refinement(root,Path(sys.argv[2])))
    writer=csv.DictWriter(sys.stdout,fieldnames=list(result[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
