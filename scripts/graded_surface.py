"""Check the six-face stellar criterion against dynamics on a fixed grid."""
import csv
from itertools import groupby
from math import fsum, isfinite, isnan, log, nan, pi, sqrt
from pathlib import Path
import sys

from cloud_prefix import history
from force_window import G, moment_ratios, saved_frames
from graded_ledger import read


def candidate(z):
    # z[i] ends at Julia face i+2. Return Julia indices including the origin.
    sub = 1
    sonic = 0
    for j,(a,b) in enumerate(zip(z,z[1:]),2):
        if abs(a["u"])>=0.25*max(a["cs"],b["cs"]) or a["rho"]<1e-10:
            break
        sub = j
    if sub>=2 and z[0]["rho"]>=1e-5:
        for j in range(sub+1,len(z)+1):
            a,b = z[j-2:j]
            c = min(a["cs"],b["cs"])
            if -a["u"]>=c:
                sonic = j
                break
    if not sonic:
        return dict(sub=sub,sonic=0,in_search=0,mach=nan,span=nan,
                    local=nan,density_jump=nan,temp_jump=nan)
    speed = z[sub-2]["u"]
    span = (speed-a["u"])/c
    return dict(sub=sub,sonic=sonic,in_search=int(sonic<=sub+6),mach=-a["u"]/c,span=span,
                local=(z[sonic-3]["u"]-a["u"])/c,
                density_jump=a["rho"]/b["rho"],temp_jump=a["T"]/b["T"])


def check_criterion(z,cross,d):
    rho = z[0]["rho"]
    atomic = rho>=1e-3 or (rho>=1e-4 and z[0]["xH2"]<0.25)
    jump = bool(cross["in_search"] and cross["span"]>0.5)
    formed = atomic and (jump or (rho>=1e-2 and cross["sub"]>=3))
    j = (cross["sonic"]-1 if cross["in_search"] else cross["sub"]) if formed else 1
    radius = float(d["R_accretion_shock"])
    if (float(d["has_protostar"])!=int(formed) or float(d["j_surface"])!=j or
        (radius!=z[cross["sonic"]-2]["r"] if formed and jump else not isnan(radius))):
        raise ValueError("Different stellar criterion")
    return formed


def momentum(z,previous,frame,n,dt):
    # At fixed faces, Δ(Mu) = M_new Δu + u_old ΔM exactly.
    def dual_mass(profile):
        m = [0.]+[r["m"] for r in profile]
        return [(m[i+2]-m[i])/2 for i in range(n-1)]

    m,m0 = dual_mass(z),dual_mass(previous)
    weights = [mass*z[i]["r"] for i,mass in enumerate(m)]
    scale,forces = moment_ratios(frame,weights)
    velocity = fsum(w*(z[i]["u"]-previous[i]["u"]) for i,w in enumerate(weights))
    loading = fsum(z[i]["r"]*previous[i]["u"]*(m[i]-m0[i]) for i in range(n-1))
    return dict(velocity_rate=velocity/(dt*scale),loading_rate=loading/(dt*scale),**forces)


def audit(root,folder,*,with_profiles=False):
    with (folder/"criterion.csv").open() as f:
        criteria = list(csv.DictReader(f))
    first,last = (int(row["step"]) for row in (criteria[0],criteria[-1]))
    _,diag = history(root/"diagnostics.csv",((i,None) for i in range(last+1)))
    groups = groupby(read(folder/"zones.csv"),key=lambda r:r["step"])
    previous = None
    for (k,time,frame),row,(step,group) in zip(saved_frames(root,first,last),criteria,groups,strict=True):
        d = diag[k]
        if step!=k or time!=float(d["time_s"]):
            raise ValueError("Mismatched time or step")
        for name,value in row.items():
            a = float(d[name])
            b = float({"true":"1","false":"0"}.get(value,value))
            if a!=b and not (isnan(a) and isnan(b)):
                raise ValueError(f"Different {name} at {k}")
        z = list(group)
        if [r["k"] for r in z]!=list(range(1,len(frame["logrho"])+1)) or z[0]["T"]!=float(d["T_c"]):
            raise ValueError("Mismatched zones")
        if not all(isfinite(v) for r in z for v in r.values()):
            raise ValueError("Invalid state")
        if previous is not None:
            old = diag[k-1]
            dt = fsum(float(d[key])-float(old[key]) for key in ("time_s","time_lo_s"))
            if dt!=float(d["dt_s"]) or dt<=0 or [r["r"] for r in previous]!=[r["r"] for r in z]:
                raise ValueError("Clock or grid mismatch")
            rho = z[0]["rho"]
            ff = sqrt(3*pi/(32*G*rho))
            cross = candidate(z)
            formed = check_criterion(z,cross,d)
            n = int(float(d["j_hydrostatic"]))-1
            if n<2 or z[n-1]["m"]!=float(d["M_hydrostatic"]):
                raise ValueError("Invalid slow core")
            forces = momentum(z,previous,frame,n,dt)
            record = dict(step=k,dt=dt,rho=rho,T=z[0]["T"],xH2=z[0]["xH2"],tff=ff,
                       density_rate=log(rho/previous[0]["rho"])*ff/dt,
                       mass_rate=log(z[n-1]["m"]/previous[n-1]["m"])*ff/dt,
                       formed=int(formed),shells=n,**cross,**forces)
            yield (record,z,d) if with_profiles else record
        previous = z


if __name__=="__main__":
    rows = list(audit(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
