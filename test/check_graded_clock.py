"""Separate momentum and velocity moments at bracketed density crossings.

Read a checked check_graded_collapse.py report. Forces are sampled on
the actual checkpoints at both sides, without interpolating accelerations.
"""
import argparse
import csv
from fractions import Fraction
from math import fsum, pi, sqrt
from pathlib import Path
from types import SimpleNamespace

from check_inner_start import GRADED, ORIGINAL
from check_mixed_support import manufactured, uniform_sphere
from check_supported_grid import nested_faces
from cloud_chemistry import D0_H2, M_H
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from compare_cloud_forces import moment_weights, snapshot, through_radius
from compare_cloud_states import shell_volume
from compare_projection_window import save
from force_window import G
from material_transport import face_values


def freefall(n):
    return sqrt(3*pi*.75/(32*G*n*M_H))


def pace(before,after):
    """The reference trajectory has d ln rho/dt = 1/t_ff(rho)."""
    n0,n1=(10**int(r[1]["logn"]) for r in (before,after))
    ref=2*(freefall(n0)-freefall(n1))
    check(ref>0,"Expected increasing density")
    def delta(i,j):
        return float(after[i]["time_s"])-float(before[j]["time_s"])
    lo,mid,hi=delta(0,2),delta(1,1),delta(2,0)
    check(0<lo<=mid<=hi,"Overlapping or reversed clocks")
    return dict(reference_s=ref,interval_s=mid,lower_s=lo,upper_s=hi,
                ratio=mid/ref,lower=lo/ref,upper=hi/ref)


def flows(state,last,graded):
    """Instantaneous fixed-face mass fluxes through one beyond the aperture."""
    rho=list(map(Fraction,state["rho"]))
    r=state["r"]
    centres=[Fraction((a+b)/2) for a,b in zip(r,r[1:])]
    check(r[0]==0 and len(centres)==len(rho) and last+1<len(rho),"Invalid sphere")
    yield 0.
    for i in range(1,last+2):
        v=state["u"][i]
        k,d,u=(i-1,i,i-2) if v>=0 else (i,i-1,i+1)
        density=rho[k] if k in (0,len(rho)-1) else face_values(Fraction(r[i]),centres,rho,k,d,u)[graded]
        yield 4*pi*r[i]**2*v*float(density)


def correction(s,last,graded):
    flow=list(flows(s.state,last,graded))
    terms=[]
    for i,weight in enumerate(moment_weights(s,last),1):
        # The middle flux cancels from the two neighbouring continuity rows.
        mass_rate=(flow[i-1]-flow[i+1])/2
        rate=-s.state["u"][i]*mass_rate/((s.mass[i-1]+s.mass[i])/2)
        terms.append(weight*rate)
    return fsum(terms),-flow[last]


def factors(r,last):
    return [uniform_sphere(r[i-1]/r[i],r[i+1]/r[i]) for i in range(1,last+1)]


def sphere(r,last):
    """Analytic responses to two separate uniform-density problems."""
    manufactured(r)
    mass=[shell_volume(a,b) for a,b in zip(r,r[1:])]
    s=SimpleNamespace(state=dict(r=r),mass=mass)
    weights=[x*w for x,w in zip(r[1:last+1],moment_weights(s,last),strict=True)]
    for name,values in zip(("transport","pressure"),zip(*factors(r,last)),strict=True):
        def mean(end):
            return fsum(w*v for w,v in zip(weights[:end],values[:end],strict=True))/fsum(weights[:end])
        yield dict(shells=len(mass),last=last,r_cm=r[last],term=name,first=values[0],
                   second=values[1],interior_min=min(values[2:-1]),interior_max=max(values[2:-1]),
                   edge=values[-1],without_edge=mean(-1),integrated=mean(last))


def contraction(s,last,transport):
    """Compare the measured transport moment with a local u ∝ r estimate."""
    r,u=s.state["r"],s.state["u"]
    slopes=[u[i]/r[i] for i in range(1,last+2)]
    if max(slopes)>=0:
        return dict(slope_spread=None,observed=None,homologous=None)
    ref=[-w*u[i]**2/r[i] for i,w in enumerate(moment_weights(s,last),1)]
    expected=fsum(w*c for w,(c,_) in zip(ref,factors(r,last),strict=True))
    return dict(slope_spread=min(slopes)/max(slopes)-1,observed=transport/fsum(ref),
                homologous=expected/fsum(ref))


def measure(run,r,graded):
    k=int(r["step"])-(r["point"]=="before")
    s=snapshot(run,k)
    check(s.time==float(r["time_s"]) and s.state["r"][36]==float(r["r_cm"]) and
          s.state["u"][36]==float(r["u_cm_s"]),"Checkpoint differs from bracket")
    n=.75*s.state["rho"][0]/M_H
    check((n>=10**int(r["logn"]))==(r["point"]=="after"),"Incorrect crossing")
    a=through_radius(s,36)
    mass_change,inflow=correction(s,36,graded)
    shift=mass_change/a["gravity_magnitude_erg"]
    transport=a["advection"]+shift
    return s,dict(solver=r["solver"],logn=r["logn"],step=k,n=n,time_s=s.time,
                t_ff_s=freefall(n),inflow_g_s=inflow,
                mass_time_s=a["mass_g"]/inflow if inflow>0 else None,
                **a,changing_mass=shift,velocity_transport=transport,
                velocity_rate=a["net"]+shift,
                **contraction(s,36,transport*a["gravity_magnitude_erg"]))


def difference(left,right):
    """Compare the fixed-face velocity change with the two endpoint rates."""
    x,a=left
    y,b=right
    dt=fsum((y.time,y.time_lo,-x.time,-x.time_lo))
    check(dt>0 and x.state["r"]==y.state["r"],"Need increasing times on a fixed grid")
    start,stop=(moment_weights(s,36) for s in (x,y))
    g0,g1=(r["gravity_magnitude_erg"] for r in (a,b))
    measured=fsum((v+w)*(y.state["u"][i]-x.state["u"][i])
                  for i,(v,w) in enumerate(zip(start,stop,strict=True),1))/(dt*(g0+g1))
    def mean(key):
        return (g0*a[key]+g1*b[key])/(g0+g1)
    return dict(solver=b["solver"],logn=b["logn"],step=b["step"],dt_s=dt,
                measured=measured,momentum=mean("net"),velocity=mean("velocity_rate"),
                gap=measured-mean("velocity_rate"))


def report(base,trial,grid,work,out):
    with (work/"brackets.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    moments=[]
    periods=[]
    changes=[]
    for root,revision,graded in ((base,ORIGINAL[0],False),(trial,GRADED[0],True)):
        label=revision[:8]
        selected=[r for r in rows if r["solver"]==label]
        check(len(selected)>=6 and len(selected)%3==0,"Need consecutive crossings")
        steps={int(r["step"]) for r in selected}
        pinned_provenance(root,work/(label+".sha256"),{0,*steps,*(k-1 for k in steps)})
        previous=None
        for i in range(0,len(selected),3):
            group=selected[i:i+3]
            check([r["point"] for r in group]==["before","linear","after"] and
                  all(int(r["logn"])==6+i//3 and r["step"]==group[1]["step"] for r in group),
                  "Missing or inconsistent density level")
            pair=[measure(root,r,graded) for r in (group[0],group[2])]
            moments.extend(row for s,row in pair)
            changes.append(difference(*pair))
            if previous:
                r=group[1]
                periods.append(dict(solver=label,logn=r["logn"],**pace(previous,group),
                                    binding_over_h2=D0_H2*float(r["neutral_molecules_s"])/
                                                    float(r["gas_loss_erg_s"])))
            previous=group
    coarse=snapshot(trial,0).state["r"]
    fine=snapshot(grid,0).state["r"]
    check(nested_faces(coarse,fine,35)[36]==72,"Expected a split central sphere")
    geometry=[*sphere(coarse,36),*sphere(fine,72)]
    out.mkdir()
    save(out/"geometry.csv",geometry)
    save(out/"moments.csv",moments)
    save(out/"changes.csv",changes)
    save(out/"pace.csv",periods)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("base","trial","grid","work","out"):
        parser.add_argument(name,type=Path)
    report(**vars(parser.parse_args()))
