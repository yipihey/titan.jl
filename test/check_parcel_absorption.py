"""Frozen-coefficient response of a homogeneous sphere to a temperature step.

The source derivative comes from the archived solver. Incoming perturbations
are zero. Only the direct group exchange and isotropic scattering respond to
the radiation perturbation, with no evolution of species, gas or velocities.
"""
from math import exp, expm1, fsum, inf, isfinite, ulp
from pathlib import Path
import sys

from check_hot_background import A_RAD, C
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save


def path_bounds(a,s,r,length):
    """Bounds on the time-integrated, attenuated path at the centre, in cm."""
    check(s>=0 and r>0 and length>=0 and all(map(isfinite,(a,s,r))),
          "Invalid transport coefficients or distance")
    def path(x):
        return -expm1(-a*x)/a if a else x
    if length<=r:
        return (path(length),)*2
    # Before the first boundary signal arrives all directions are equivalent.
    # At later times the shortest escape distance from the centre is r.
    lo=path(r)
    chi=a+s
    if not s:
        return lo,lo
    check(chi>=0,"Outside the nonnegative total extinction benchmark")
    # For isotropic directions anywhere inside the sphere the mean distance
    # to the boundary is at most r. The attenuated path is concave in distance.
    # Bound each new scattering by the same operator norm. The form below
    # preserves small absorption in the optically thick limit.
    tau=chi*r
    if chi:
        denom=a+s*exp(-tau) if a>=0 else chi+s*expm1(-tau)
        check(denom>0,"No contraction bound for this gain")
        hi=-expm1(-tau)/denom
    else:
        check(s*r<1,"No contraction bound for this gain")
        hi=r/(1-s*r)
    if a>=0 and isfinite(length):
        hi=min(hi,path(length))
    # The two evaluation orders can differ by an ulp when bounds coincide.
    check(lo<=hi+4*ulp(lo),"Inconsistent path bounds")
    return lo,max(hi,lo)


def load_table(path,keys):
    table={}
    for row in records(path):
        key=tuple(int(row[k]) if k!="h" else float(row[k]) for k in keys)
        check(key not in table,"Duplicate entry")
        table[key]={k:float(v) for k,v in row.items()}
    return table


def coefficients(zone,bands):
    check(abs(fsum(b["weight"] for b in bands)-1)<=8*ulp(1.),"Planck weights")
    for b in bands:
        rho=zone["rho"]
        hd=zone["hd"] if b["g"]==1 else 0.
        a=rho*b["absorption"]+hd
        s=rho*b["scattering"]
        if b["g"]==1:
            check(rho*(b["absorption"]+b["scattering"])+hd==zone["ext"],
                  "Inconsistent IR sweep extinction")
        yield a,s,b["weight"]


def response(coeff,r,length,q):
    parts=[]
    for (a,s,_),rate in zip(coeff,q,strict=True):
        lo,hi=path_bounds(a,s,r,length)
        parts.append(sorted((lo*rate,hi*rate)))
    return (fsum(x[0] for x in parts),fsum(x[1] for x in parts),
            fsum(max(map(abs,x)) for x in parts))


def reduce(root,run,out):
    zones=load_table(root/"zones.csv",("step","k"))
    bands=load_table(root/"bands.csv",("step","k","g"))
    sources=load_table(root/"sources.csv",("step","k","g","h"))
    ids=sorted({step for step,_ in zones})
    pinned_provenance(run,run/"pin/prefix.sha256",ids)
    snapshots={k:read(checkpoint(run,k),precise=True)[2] for k in ids}
    steps={int(x["step"]):float(x["dt_s"]) for x in records(run/"pin/solver.csv")}
    widths=sorted({x[-1] for x in sources},reverse=True)
    check(widths==[2.**-n for n in (11,12,13)],"Missing temperature probe")
    results=[]
    sensitivities=[]
    for (step,k),z in zones.items():
        x=snapshots[step]
        check((x["T"][k-1],x["rho"][k-1],x["r"][k],x["w"][k])==
              (z["T"],z["rho"],z["r"],z["speed"]),"Wrong zone or face")
        # For the cloud use the same shared face for both neighbours.
        face=136 if k in (136,137) else k
        r=zones[step,face]["ell"]/2
        group=[bands.pop((step,k,g)) for g in range(1,7)]
        check(all(b["energy"]==x[f"E_{g}"][k-1] for g,b in enumerate(group,1)),
              "Wrong group energy")
        coeff=list(coefficients(z,group))
        check(z["T"]>0 and z["rho"]>0 and r>0,"Unphysical sample")
        a,s,_=coeff[0]
        dt=steps[step] if step else 0.
        row=dict(step=step,k=k,face=face,T=z["T"],radius_cm=r,dt_s=dt,light_s=r/C,
                 tau_abs=a*r,tau_scat=s*r,tau_hd=z["hd"]*r,
                 t_abs_s=1/(C*a) if a>0 else None,
                 ambient_over_lte=fsum(b["energy"] for b in group)/(A_RAD*z["T"]**4))
        # Only use a thermal source for this independent passive comparison.
        if all(x>=0 for x,_,_ in coeff):
            q=[x*w for x,_,w in coeff]
            lo=response(coeff,r,r,q)[0]
            # The lower bound at one crossing applies for all later times.
            steady=response(coeff,r,inf,q)
            row.update(lte_cross=lo,lte_upper=steady[1],lte_step_upper=response(coeff,r,C*dt,q)[1])
        else:
            row.update(lte_cross=None,lte_upper=None,lte_step_upper=None)
        results.append(row)
        if (step,k,1,widths[0]) not in sources:
            continue
        for h in widths:
            # Divide by c d(aT^4)/dlnT. All groups use the same normalization.
            q=[]
            for g in range(1,7):
                v=sources.pop((step,k,g,h))
                q.append((v["high"]-v["low"])/(8*h*C*A_RAD*z["T"]**4))
            for factor in (0.5,1.,2.):
                R=factor*r
                lo,hi,total=response(coeff,R,inf,q)
                time=response(coeff,R,C*dt,q)
                sensitivities.append(dict(step=step,k=k,h=h,radius_factor=factor,
                                          lower=lo,upper=hi,absolute=total,
                                          step_lower=time[0],step_upper=time[1],step_absolute=time[2]))
    check(not bands and not sources,"Unmatched group samples")
    save(out/(root.name+".csv"),results)
    save(out/(root.name+"-response.csv"),sensitivities)


if __name__=="__main__":
    raw,cold,hot,out=map(Path,sys.argv[1:])
    out.mkdir()
    reduce(raw/"cold",cold,out)
    reduce(raw/"hot",hot,out)
