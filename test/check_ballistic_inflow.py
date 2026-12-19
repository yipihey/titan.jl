"""Steady ballistic inflow on a geometric grid and cold minima on Run 104."""
from itertools import groupby
from math import exp, fsum, log, log10, pi, sinh, sqrt
import csv
from hashlib import sha256
from pathlib import Path
import sys
import tomllib

from check_formation_density import SCHEMES
from check_upstream_work import half_width, kinetic, sample
from check_cloud_energy import f32
from cloud_prefix import collect, file_digest
from compare_cloud_forces import R_SUN
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import save
from force_window import saved_frames


def ballistic(h,method):
    """Dimensionless, GM=1. Target shell [1,exp(h)], far from both boundaries."""
    if h<=0:
        raise ValueError("Expected increasing geometric faces")
    r=[exp(i*h) for i in range(-2,4)]
    u=[-sqrt(2/x) for x in r]
    centres=[(a+b)/2 for a,b in zip(r,r[1:])]
    rho=[2/(a**1.5+b**1.5) for a,b in zip(r,r[1:])]
    m=[d*shell_volume(a,b) for d,a,b in zip(rho,r,r[1:])]
    flux=[]
    gravity=[]
    for j in (2,3):
        x=r[j]
        rate=4*pi*x*x*u[j]*method(rho,centres,r,u[j],j)
        flux.append(rate)
        dual=(m[j-1]+m[j])/2
        jump=(1/r[j-1]-1/r[j+1])/2
        gravity.append(m[2]/(2*dual)*(-rate*jump+dual*u[j]/x**2))
    # Set only the diagnostic pressure scale. No pressure enters the trajectory.
    pressure=rho[2]*((u[2]+u[3])/2)**2/(5/3)
    compression=4*pi*pressure*(r[2]**2*u[2]-r[3]**2*u[3])
    ratio=-flux[0]/(4*pi*sqrt(2))
    inertia=2*sinh(1.5*h)/(3*sinh(h))
    correction=fsum(gravity)/compression
    kin=kinetic(dict(u=u,r=r),3,*flux)/compression
    return dict(h=h,scheme=method.__name__,flux_ratio=ratio,outer_ratio=-flux[1]/(4*pi*sqrt(2)),
                inertia=inertia,gravity=correction,kinetic=kin,total=correction+kin)


def minimum(samples):
    """Require a unique interior minimum, resolved even after Float32 rounding."""
    mid=min(samples,key=samples.get)
    check(min(samples)<mid<max(samples),"Temperature minimum at interval boundary")
    upper=samples[mid]+half_width(samples[mid])
    check(all(upper<v-half_width(v) for i,v in samples.items() if i!=mid),
          "Unresolved minimum")
    return mid


def measurements(root,first,last):
    tab=collect(root,last,start=1862)
    diag=csv.DictReader(tab["diagnostics.csv"].decode().splitlines())
    h=tomllib.loads((root/"config.toml").read_text())["hydro"]
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    _,_,base=read(checkpoint(root,first),precise=True)
    grid=base["r"]
    radii=[x/R_SUN for x in grid]
    grid_logs=tuple(f32(log10(r)) for r in radii[1:])
    shocks={}
    for row in diag:
        step=int(float(row["step"]))
        if first<=step<=last:
            j=radii.index(float(row["R_accretion_shock"]))
            shocks[step]=(j,(float(row["time_s"]),float(row["time_lo_s"])))
    check(list(shocks)==list(range(first,last+1)),"Missing diagnostic")
    frames={}
    for step,clock,f in saved_frames(root,first,last,precise=True):
        check(clock==shocks[step][1] and tuple(f["logr_o"])==grid_logs,"Grid or clock mismatch")
        frames[step]=f
    for j,group in groupby(shocks,key=lambda i:shocks[i][0]):
        steps=list(group)
        for d in (2,3):
            k=j+d
            logs={i:frames[i]["logT"][k-1] for i in steps}
            at=minimum(logs)
            path=checkpoint(root,at)
            _,clock,s=read(path,precise=True)
            check(clock==shocks[at][1] and s["r"]==grid,"Different checkpoint")
            f=frames[at]
            if d==3:
                check(f["cv_Dmix"][k-1]==0 and not any(s["w"][k-1:k+1]),
                      "Mixing active at third shell")
            r=sample(at,s,f,h,halo,k-1,k)
            spacing=log(grid[k]/grid[k-1])
            ref=ballistic(spacing,SCHEMES[0])
            yield dict(first=steps[0],last=steps[-1],shock=j,offset=d,step=at,k=k,h=spacing,
                       T=r["T"],mach=r["mach"],xH2=r["xH2"],compression=r["compression"],
                       viscous=r["viscous"],h2_lines=r["h2_lines"],transport=r["transport"],
                       potential=r["potential"],gravity=r["face_density_gravity"],
                       kinetic=r["face_density_kinetic"],parabola=r["parabola_gravity"],
                       inverse_area=r["inverse_area_gravity"],
                       correction_over_pdv=r["face_density_gravity"]/r["compression"],
                       ballistic_over_pdv=ref["gravity"]*r["mach"]**2,
                       temperatures_sha256=sha256("".join(f"{i} {v.hex()}\n" for i,v in logs.items()).encode()).hexdigest(),
                       checkpoint_sha256=file_digest(path))


def audit(root,out):
    # The first two diagnosed positions end when the next face is selected.
    # Freeze the third interval at the last available step of this study.
    data=list(measurements(root,1911,2228))
    check([(r["shock"],r["offset"]) for r in data]==
          [(j,d) for j in (27,28,29) for d in (2,3)],"Unexpected shock sequence")
    h=data[-1]["h"]
    out.mkdir()
    save(out/"minima.csv",data)
    save(out/"inflow.csv",(dict(subdivision=n,**ballistic(h/n,method))
                           for n in (1,2,4,8,16,32,64) for method in SCHEMES))


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
