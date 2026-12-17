"""Compare path and time refinement with exact terminal and mean flux."""
from decimal import Decimal as D, localcontext
import math
from pathlib import Path
import sys
import tomllib

from check_ir_schedule import attenuation, differences, initial_profile, records, require, save, trace


def average(ray,face,distance,bath):
    """Integrate the emerging signal from elapsed length 0 to distance.

    Until a new incoming signal reaches the exit, its intensity at s
    is the initial exit plus (q-B) times the effective emitting length,
    where B represents only the old profile. For a constant mean M,
    B=chi*M. After a full crossing the incoming timeline contributes
    its remaining integral multiplied by the full transmission.
    """
    left=distance
    transmission=D(1)
    flat=shaped=D(0)
    for i in range(face-1,-1,-1):
        length,chi,q,mean,t,v=ray[i]
        span=min(left,length)
        ramp=(span-attenuation(chi,span)[1])/chi if chi else span**2/2
        incident,source=initial_profile(mean,bath,chi,q,length)
        exit0=t*incident+v*source
        left-=span
        tail=q*v*left
        flat+=transmission*(span*mean+(q-chi*mean)*ramp+tail)
        shaped+=transmission*(span*exit0+(q-source)*ramp+tail)
        if not left:
            break
        transmission*=t
    return flat/distance,shaped/distance


def summarize(root,folder,out):
    frozen=root/"rays270/frozen"
    with localcontext() as ctx:
        ctx.prec=64
        final=trace(root,frozen)
        mean=trace(root,frozen,average)
        ctx.prec=80
        require(mean==trace(root,frozen,average),"Unresolved average")
    base={(r["method"],r["schedule"],int(r["bins"]),int(r["k"])):float(r["flux"])
          for r in records(frozen/"history.csv")}
    samples=iter(records(folder/"flux.csv"))
    transport=iter(records(folder/"transport.csv"))
    merges=iter(records(folder/"merging.csv"))
    raw={}
    table=[]
    def case(method,schedule,bins,p=None,capacity=None,relative=None):
        terminal=[]
        values=[]
        low=math.inf
        rays=method in ("flight","merge","curvature")
        stream=(transport if method=="flight" else merges) if rays else samples
        for k in range(1,102):
            r=next(stream)
            require((r["schedule"],int(r["bins"]),int(r["k"]))==(schedule,bins,k),"Order changed")
            if rays:
                minimum=float(r["minimum_I"])
                check=(int(r["pieces"]),float(r["peak"]),int(r["before"]),float(r["gap"]))
                if k==1:
                    pieces,balance,before,gap=check
                require((pieces,balance,before,gap)==check and
                        int(r["piece_bytes"])==pieces*4*8 and
                        0<=balance<math.inf and 0<=gap<math.inf and 0<pieces<=before,"Bad flight record")
                if method=="flight":
                    require(int(r["capacity"])==capacity,"Changed capacity")
                else:
                    require(float(r["relative"])==relative and r["protect"]==str(method=="curvature").lower(),
                            "Changed merge budget or curvature rule")
                if capacity:
                    require(pieces<=101*102*capacity and before<=101*102*(capacity+1),
                            "Exceeded storage bound")
            else:
                require((r["method"],int(r["p"]))==(method,p),"Changed method")
                minimum=float(r["low"])
                f=float(r["flux"])
                if p==1:
                    require(f==base[method,schedule,bins,k],"Inconsistent unsplit flux")
                require(math.isfinite(f),"Invalid endpoint")
                terminal.append(f)
                pieces,balance,before,gap=101*102*p,None,None,None
            require(math.isfinite(minimum) and minimum>=0,"Nonphysical intensity")
            low=min(low,minimum)
            values.append(float(r["mean_flux"]))
        require(all(map(math.isfinite,values)),"Bad flux")
        if capacity==0:
            raw[schedule,bins]=values
        row=dict(p=p,method=method,schedule=schedule,bins=bins,pieces=pieces,
                 capacity=capacity,relative=relative,peak_pieces=before,projection_gap=gap,
                 min_I=low,peak_balance=balance,
                 compression_delta=differences(values,raw[schedule,bins])[0] if rays else None)
        ref="constant" if rays else method
        for key,v,t in (("mean",values,mean),("end",terminal,final)):
            y=[s[ref] for s in t]
            row[key+"_error"],row[key+"_face"]=differences(v,y) if v else (None,None)
            # Exclude the fully diffusive interior for a second measure.
            selected=[i for i,s in enumerate(t) if s["tie"]>0]
            row[key+"_streaming"]=max(abs(v[i]-y[i]) for i in selected) if v else None
            for k in (31,38,39):
                row[f"{key}_delta_{k}"]=v[k-1]-y[k-1] if v else None
        table.append(row)
    for p in (1,2,4,8,16,32):
        for method in ("constant","shape"):
            for schedule in ("direct","matched"):
                for bins in (1,8,32):
                    case(method,schedule,bins,p)
    for capacity in (0,2,4,8,16,32,64):
        for schedule in ("direct","matched"):
            for bins in (1,8,32,64):
                case("flight",schedule,bins,capacity=capacity)
    cfg=tomllib.loads((root/"to270/window/config.toml").read_text())["solver"]
    for method in ("merge","curvature"):
        for tol in (cfg["dterr_rtol"],cfg["newton_tol"],math.sqrt(math.ulp(1.)),0.):
            for schedule in ("direct","matched"):
                for bins in (1,8,32,64):
                    case(method,schedule,bins,relative=tol)
    require(all(next(it,None) is None for it in (samples,transport,merges)),"Extra rows")
    out.mkdir()
    save(out/"mean.csv",mean)
    save(out/"results.csv",table)


if __name__=="__main__":
    summarize(*map(Path,sys.argv[1:]))
