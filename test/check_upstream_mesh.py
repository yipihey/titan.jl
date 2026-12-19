"""Compare upstream work on nested cloud histories at a common shock radius."""
from itertools import pairwise
from math import fsum
from pathlib import Path
import sys
import tomllib

from aperture_history import elapsed
from check_formation_work import gravity_work
from check_supported_grid import support_pair
from check_upstream_work import half_width, sample
from cloud_centre import L_SUN, M_SUN
from cloud_prefix import file_digest, performance_clock
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import R_SUN
from compare_cloud_states import checkpoint_frames, shell_volume
from compare_projection_window import records, save

FIELDS=("T","xH2","compression","gravity","grouped_gravity","kinetic","viscous","h2_lines")
ANCHORS=(18,19,20,21)


def verify_pressure(s,k,r):
    # The Explorer's diagnostic c_s² is (5/3) P / rho here. Its stored
    # Mach number rounds independently of the pressure force and Pt/P.
    mach=r["mach"]
    width=half_width(mach)
    check(mach>width,"Unresolved inflow speed")
    speed=(s["u"][k-1]+s["u"][k])/2
    scale=s["rho"][k-1]*speed**2/(5/3)
    check(scale/(mach+width)**2<=r["p"]+r["width"] and
          scale/(mach-width)**2>=r["p"]-r["width"],"Incompatible pressure estimates")


def measure(root,initial,stride,start,stop):
    grid=initial.state["r"]
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    shock=grid[15*stride]/R_SUN
    records_by_step={int(float(r["step"])):r for r in records(root/"diagnostics.csv")
                     if start-1<=float(r["step"])<=stop+1}
    for k in (start-1,stop+1):
        check(float(records_by_step[k]["R_accretion_shock"])!=shock,"Incomplete shock interval")
    for f,t,s in checkpoint_frames(root,start,stop):
        step=int(t["step"])
        stamp=performance_clock(t)
        d=records_by_step[step]
        check(s["r"]==grid and (float(d["time_s"]),float(d["time_lo_s"]))==stamp and
              float(d["R_accretion_shock"])==shock,"Different shock position, mesh or clock")
        # Cells 35 and 36 together cover exactly the same volume as 18.
        zones=range(17*stride+1,18*stride+1)
        m=[s["rho"][k-1]*shell_volume(grid[k-1],grid[k]) for k in zones]
        samples=[sample(step,s,f,initial.config["hydro"],halo,15*stride+1,k) for k in zones]
        for k,r in zip(zones,samples,strict=True):
            verify_pressure(s,k,r)
        def mean(name):
            return fsum(a*r[name] for a,r in zip(m,samples,strict=True))/fsum(m)
        def power(name):
            return fsum(r[name] for r in samples)
        cells={j:dict(radius_cm=grid[j],u_cm_s=s["u"][j],mass_sun=s["m"][j]/M_SUN,
                      rho=s["rho"][j-1]) for j in range(1,21*stride+1)}
        faces=list(gravity_work(cells,halo,19,stride))
        grouped=faces[17].correction/L_SUN
        if stride==1:
            check(grouped==power("face_density_gravity"),"Changed reference operator")
        yield dict(nz=len(s["rho"]),step=step,time_s=stamp[0],time_lo_s=stamp[1],
                   T=mean("T"),xH2=mean("xH2"),compression=power("compression"),
                   gravity=power("face_density_gravity"),grouped_gravity=grouped,
                   kinetic=power("face_density_kinetic"),viscous=power("viscous"),
                   h2_lines=power("h2_lines"),
                   **{f"m{j}":s["m"][j*stride]/M_SUN for j in ANCHORS},
                   sha256=file_digest(checkpoint(root,step)))


def average(data,key,lo,hi):
    """Integrate linear segments in time, cutting the ends at mass crossings."""
    check(data[0][key]<=lo<hi<=data[-1][key],"Unbracketed interval")
    spans=[]
    for a,b in pairwise(data):
        dt=elapsed(a,b)
        width=b[key]-a[key]
        check(dt>0 and width>0,"Nonmonotone clock or mass")
        u=max(0.,(lo-a[key])/width)
        v=min(1.,(hi-a[key])/width)
        if u<v:
            spans.append((a,b,dt*(v-u),(u+v)/2))
    seconds=fsum(s[2] for s in spans)
    def mean(name):
        return fsum(dt*((1-x)*a[name]+x*b[name]) for a,b,dt,x in spans)/seconds
    return dict(dt_s=seconds,**{name:mean(name) for name in FIELDS})


def audit(base,fine,out):
    (a,b,index),_=support_pair(base,0,fine,0,bisect_log=35)
    check(index[:22]==list(range(0,43,2)),"Unexpected shared faces")
    runs=[list(measure(base,a,1,694,744)),list(measure(fine,b,2,704,737))]
    summaries=[]
    for j in ANCHORS:
        key=f"m{j}"
        lo=max(r[0][key] for r in runs)
        hi=min(r[-1][key] for r in runs)
        for run in runs:
            summaries.append(dict(nz=run[0]["nz"],face=j,r_Rsun=a.state["r"][j]/R_SUN,
                                  lower=lo,upper=hi,**average(run,key,lo,hi)))
    out.mkdir()
    save(out/"profiles.csv",runs[0]+runs[1])
    save(out/"matched.csv",summaries)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
