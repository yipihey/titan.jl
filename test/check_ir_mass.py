"""Distinguish net inflow, internal transfer and loss of density increments."""
from fractions import Fraction as Q
import math
from pathlib import Path
import subprocess
import sys

from check_radiation_trace import rows, save
from check_cloud_ir_window import verify_distributed_parent
from cloud_prefix import clock_after
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import read, shell_volume
from refinement_mass import fixed_inflow, mass_change

B=Q((1-GAMMA)**2/(GAMMA*(2-GAMMA)))


def face_density(d,centres,r,speed,j):
    """Reconstruct the harmonic van Leer slope in the donor shell."""
    i=j-1 if speed>=0 else j
    if i==0 or i==len(d)-1:
        return d[i]
    a=(d[i]-d[i-1])/(centres[i]-centres[i-1])
    b=(d[i+1]-d[i])/(centres[i+1]-centres[i])
    slope=2*a*b/(a+b) if (a>0 and b>0) or (a<0 and b<0) else 0.
    return d[i]+slope*(r[j]-centres[i])


def stage_flux(data,initial,rho,u,step,idx,theta,dt):
    r=initial["r"]
    centres=[(x+y)/2 for x,y in zip(r[:-1],r[1:],strict=True)]
    d=[theta*x["rho"]+(1-theta)*v for x,v in zip(data,initial["rho"],strict=True)]
    prev=0.
    for j,x in enumerate(data,1):
        assert (x["id"],x["step"],x["k"],x["theta"],x["dt"])==(idx,step,j,theta,dt)
        assert x["r"]==r[j] and x["V"]==shell_volume(r[j-1],r[j])
        assert x["rc"]==centres[j-1] and x["d"]==d[j-1]
        v=theta*x["u"]+(1-theta)*initial["u"][j]
        assert v==x["velocity"] and prev==x["inner"]
        if j==len(data):
            assert v==u<0
            donor=rho
        else:
            donor=face_density(d,centres,r,v,j)
        prev=4*math.pi*r[j]*r[j]*v*donor
        assert x["outer"]==prev


def terms(a,x,y):
    """Use exact rational arithmetic on the saved binary64 values.

    The local nearest density holds all converged face fluxes and the
    stage's input mass fixed. It is a precision test only.
    """
    V=Q(x["V"])
    tr,bdf=Q(x["dt"]),Q(y["dt"])
    d0,d1,d2=map(Q,(a,x["rho"],y["rho"]))
    m1,m2=moved(x),moved(y)
    actual=(d2-d0)*V
    expected=(1+B)*m1+m2
    star=d1+B*(d1-d0)
    tr_error=(d1-d0)*V-m1
    end_error=(d2-star)*V-m2
    assert actual-expected==(1+B)*tr_error+end_error
    stored=(1+B)*tr*Q(x["mass"])+bdf*Q(y["mass"])
    def nearest(base,delta,actual):
        target=base+delta/V
        nearest=Q(float(target))
        return (nearest-target)*V,nearest!=actual
    e1,other1=nearest(d0,m1,d1)
    e2,other2=nearest(star,m2,d2)
    return dict(actual=actual,expected=expected,gap=actual-expected,
                row=stored,nearest=(1+B)*e1+e2,other_tr=int(other1),other_end=int(other2),
                thermal=(1+B)*tr*Q(x["thermal"])+bdf*Q(y["thermal"]))


def moved(row):
    return Q(row["dt"])*(Q(row["inner"])-Q(row["outer"]))


def split_storage(initial,x,y):
    """Ideal storage experiment only. Keep both converged fluxes fixed.

    Use exact intermediates so the remaining error measures just two
    binary64 values per density, independent of implementation arithmetic.
    """
    def store(d):
        high=Q(float(d))
        return high+Q(float(d-high))
    V=Q(x["V"])
    tr=store(initial+moved(x)/V)
    return store(tr+B*(tr-initial)+moved(y)/V)


def audit(root,parent,folder,start,n,*,control=None):
    rho,u=fixed_inflow(root)
    config,time,first=read(parent/f"trial-{start}.h5",precise=True)
    prev=first
    r=first["r"]
    # The origin has zero area and an identically zero mass flux.
    # The solved velocity row may retain a nonzero numerical residual.
    assert r[0]==0 and prev["u"][-1]==u
    peak_origin=abs(prev["u"][0])
    seq=rows(folder/"sequence.csv")
    assert len(seq)==n
    layers=[[] for _ in first["rho"]]
    if control:
        carried=list(map(Q,first["rho"]))
        trace=iter(rows(folder/"continuity.csv"))
        assert seq==rows(control/"sequence.csv")
    total=weighted=Q(0)
    for i,s in enumerate(seq,1):
        dt=float(s["dt_s"])
        step=start+i
        assert int(s["step"])==step and int(s["goal"])==i
        assert int(s["rejected_error"])==int(s["rejected_newton"])==0
        file=f"trial-{step}.h5"
        cfg,t,end=read(folder/file,precise=True)
        assert t==clock_after(time,dt) and cfg==config and end["r"]==r
        assert end["u"][-1]==u
        peak_origin=max(peak_origin,abs(end["u"][0]))
        if control:
            subprocess.run(["h5diff","-q",control/file,folder/file],check=True)
            def stage():
                return [{k:float(v) for k,v in next(trace).items()} for _ in layers]
            x,y=stage(),stage()
            stage_flux(x,prev,rho,u,step,2*i-1,.5,GAMMA*dt)
            stage_flux(y,prev,rho,u,step,2*i,1.,C2*dt)
            for j,layer in enumerate(layers):
                assert y[j]["rho"]==end["rho"][j] and y[j]["T"]==end["T"][j]
                assert y[j]["u"]==end["u"][j+1]
                layer.append(terms(prev["rho"][j],x[j],y[j]))
                carried[j]=split_storage(carried[j],x[j],y[j])
        total+=Q(dt)
        weighted+=(1+B)*Q(GAMMA*dt)+Q(C2*dt)
        prev,time=end,t
    mass=mass_change(r,first["rho"],end["rho"])
    inflow=-Q(4*math.pi*r[-1]*r[-1]*u*rho)*total
    gap=mass["delta_g"]-float(inflow)
    summary=dict(bins=n,seconds=float(total),peak_origin_cm_s=peak_origin,inflow_g=float(inflow),**mass,
                 missing_fraction=-gap/float(inflow),gap_over_spacing=gap/mass["spacing_g"])
    if not control:
        return summary,[]
    assert next(trace,None) is None
    # Summing over shells cancels all interior face fluxes exactly.
    # Include the represented TR and BDF durations in this identity.
    assert sum(x["expected"] for layer in layers for x in layer)==inflow*weighted/total
    shells=[]
    for j,layer in enumerate(layers):
        sums={key:sum(x[key] for x in layer) for key in layer[0]}
        V=Q(shell_volume(r[j],r[j+1]))
        origin=Q(first["rho"][j])
        one=Q(float(origin+sums["expected"]/V))
        assert sums["actual"]==(Q(end["rho"][j])-origin)*V
        shells.append(dict(bins=n,shell=j+1,spacing_g=float(V*math.ulp(end["rho"][j])),
            once_g=float((one-origin)*V-sums["expected"]),
            carried_g=float((carried[j]-origin)*V-sums["expected"]),
            worst_row_g=float(max(abs(x["row"]-x["gap"]) for x in layer)),
            **{k:float(v) for k,v in sums.items()}))
    worst=max(shells,key=lambda x:abs(x["gap"]))
    def sum_field(key):
        return math.fsum(x[key] for x in shells)
    summary.update(stage_gap_g=sum_field("gap"),row_g=sum_field("row"),
        worst_row_g=max(x["worst_row_g"] for x in shells),
        nearest_g=sum_field("nearest"),once_g=sum_field("once_g"),
        carried_g=sum_field("carried_g"),gross_carried_g=math.fsum(abs(x["carried_g"]) for x in shells),
        other_tr=int(sum_field("other_tr")),other_end=int(sum_field("other_end")),
        peak_shell=worst["shell"],peak_g=worst["gap"],thermal_erg=sum_field("thermal"))
    return summary,shells


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<7:
        raise RuntimeError("Expected RUN PARENT TRIAL CONTROL_OR_DASH START LEVELS...")
    root,parent,folder=map(Path,sys.argv[1:4])
    start=int(sys.argv[5])
    verify_distributed_parent(parent/f"trial-{start}.h5",start)
    results,profiles=[],[]
    for n in map(int,sys.argv[6:]):
        leaf=f"bins-{n}"
        control=None if sys.argv[4]=="-" else Path(sys.argv[4])/leaf
        s,p=audit(root,parent,folder/leaf,start,n,control=control)
        results.append(s)
        profiles.extend(p)
    save(folder/"mass.csv",results)
    if profiles:
        save(folder/"shells.csv",profiles)
