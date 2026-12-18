"""Instantaneous moving-frame checks of the sonic crossing in both collapse grids."""
from itertools import groupby
from math import exp, fsum, isfinite, log, pi
from pathlib import Path
import sys
import tomllib

from check_cloud_surface import rows
from check_inner_formation import transition
from cloud_centre import M_SUN
from cloud_chemistry import M_H
from cloud_common_time import time
from compare_cloud_forces import R_SUN
from compare_projection_window import save

YEAR = 31557600


def relative_gap(gap,scale):
    if scale==0:
        if gap!=0:
            raise ValueError("Nonzero storage in a zero-flux balance")
        return 0.
    return gap/scale


def closure(terms, scale):
    # Algebraic identity, not a physical cut. The scale includes uncancelled
    # fluxes. Allow roundoff in the two unit conversions, face areas, products,
    # divisions and additions on the two independent paths (under 64 operations).
    gap = abs(fsum(terms))
    if not isfinite(gap) or gap > 64*sys.float_info.epsilon*scale:
        raise ValueError(f"Failed discrete balance {gap} on scale {scale}")
    return relative_gap(gap,scale)


def assemble(face, transport):
    """Check the native dual fluxes against the separately replayed acceleration."""
    prev_r = prev_u = prev_mdot = 0.
    cells = {}
    for i,(r,q) in enumerate(zip(face,transport,strict=True),1):
        if r["step"]!=q["step"] or r["face"]!=q["shell"] or r["face"]!=i:
            raise ValueError("Mismatched transport record")
        radius,u = r["radius_cm"],r["u_cm_s"]
        rc = (prev_r+radius)/2
        area = 4*pi*rc**2
        mdot = -r["inward_sun_yr"]*M_SUN/YEAR
        closure([2*q["flux"],-mdot,-prev_mdot],abs(mdot)+abs(prev_mdot))
        if not (radius>prev_r and min(r["rho"],r["cs_inner"],q["gas"],r["T"])>0
                and q["heat"]>=0 and all(map(isfinite,q.values()))):
            raise ValueError("Invalid shell")
        lever = rc**3*q["stress"]
        if i>1:
            heating = 4*pi*lever*(prev_u/prev_r-u/radius)
            closure([heating,-q["heat"]],4*pi*abs(lever)*(abs(prev_u/prev_r)+abs(u/radius)))
        cells[i] = dict(**r,**{k:v for k,v in q.items() if k!="step"},
                        rc=rc,area=area,lever=lever,p=q["gas"]+q["turbulent"])
        prev_r,prev_u,prev_mdot = radius,u,mdot
    for i in range(1,len(cells)):
        a,b=cells[i],cells[i+1]
        area = 4*pi*a["radius_cm"]**2
        for key,x,y in (("pressure",area*a["p"],area*b["p"]),
                        ("advection",a["flux"]*a["velocity"],b["flux"]*b["velocity"]),
                        ("viscosity",4*pi*a["lever"]/a["radius_cm"],4*pi*b["lever"]/a["radius_cm"])):
            closure([x,-y,-a[key]*a["dual_g"]],abs(x)+abs(y))
    return cells


def locate(cells,j):
    """Interpolate the native sonic test. Its crossing is not assumed to be a shock."""
    a,b=cells[j-1],cells[j]
    def sound(c):
        return min(c["cs_inner"],c["cs_outer"])
    x,y=a["radius_cm"],b["radius_cm"]
    low,high = -a["u_cm_s"]/sound(a), -b["u_cm_s"]/sound(b)
    if not low<1<=high or x<=0:
        raise ValueError("Missing sonic bracket")
    u=(1-low)/(high-low)
    v=(1-low)*sound(a)/((1-low)*sound(a)+(high-1)*sound(b))
    heat=fsum(c["heat"] for c in cells.values())
    return dict(sonic=x*exp(u*log(y/x)),linear=x+u*(y-x),deficit=x+v*(y-x),
                heating=fsum(c["heat"]*c["rc"] for c in cells.values())/heat if heat else None)


def derivative(prev,now,nxt,dt0,dt1):
    """Slope of the quadratic through three unequal-time samples."""
    left=(now-prev)/dt0
    right=(nxt-now)/dt1
    return (dt1*left+dt0*right)/(dt0+dt1)


def boundary(c,v):
    # The first pair uses uniform gas states, per unit area. The second
    # retains the solver's mass flux and the area swept by the translating
    # boundary. The frame speed v is frozen for the instantaneous budget.
    relative=c["velocity"]-v
    mass=c["rho"]*relative
    pressure=c["p"]+c["stress"]
    swept=c["area"]*c["rho"]*v
    flux=c["flux"]-swept
    return dict(mach=-relative/c["cs_inner"],j=mass,pi=mass*relative+pressure,
                swept=swept,swept_p=swept*relative,flux=flux,
                thrust=flux*relative+c["area"]*pressure)


def mass_speed(a,b):
    """Only speed for which the two uniform states transmit the same mass per area."""
    if a["rho"]==b["rho"]:
        return None
    return (a["rho"]*a["velocity"]-b["rho"]*b["velocity"])/(a["rho"]-b["rho"])


def ledger(samples,lo,hi,v,dt0,dt1):
    """Translate the two boundaries of a band of velocity nodes at speed v."""
    _,cells,_=samples
    a,b=cells[lo],cells[hi]
    left,right=boundary(a,v),boundary(b,v)
    faces=range(lo,hi)
    mass=fsum(cells[i]["dual_g_s"] for i in faces)
    # Momentum and mass in the translating frame, before sweeping the boundaries.
    force=fsum(cells[i]["dual_g"]*cells[i]["momentum_per_mass"]-v*cells[i]["dual_g_s"]
               for i in faces)
    gravity,radiation=(fsum(cells[i]["dual_g"]*cells[i][key] for i in faces)
                       for key in ("gravity","radiation"))
    # Sum the area-weighted pressure gradient by parts. Viscosity uses
    # the operator's r_center³ / r_face lever, not the pressure area.
    geometry=[]
    for i in faces:
        c,d=cells[i],cells[i+1]
        r=c["radius_cm"]
        area=4*pi*r**2
        geometry.extend(((area-c["area"])*c["p"], (d["area"]-area)*d["p"],
                         (4*pi*c["lever"]/r-c["area"]*c["stress"]),
                         (d["area"]*d["stress"]-4*pi*d["lever"]/r)))
    sweep=right["swept"]-left["swept"]
    sweep_p=right["swept_p"]-left["swept_p"]
    dm=mass+sweep
    dq=force+sweep_p
    mass_scale=abs(a["flux"])+abs(b["flux"])+abs(left["swept"])+abs(right["swept"])
    scale=fsum(abs(c["flux"])*(abs(c["velocity"])+abs(v))+
               abs(q["swept_p"])+c["area"]*(c["p"]+abs(c["stress"]))
               for c,q in ((a,left),(b,right)))+abs(gravity)+abs(radiation)+fsum(map(abs,geometry))
    mass_gap=closure([dm,right["flux"],-left["flux"]],mass_scale)
    mom_gap=closure([dq,right["thrust"],-left["thrust"],-gravity,-radiation,*(-x for x in geometry)],scale)
    # Independent storage estimate at this same fixed set of indices in
    # the neighbouring checkpoints. The same sweep is added analytically.
    masses=[fsum(s[i]["dual_g"] for i in faces) for s in samples]
    momenta=[fsum(s[i]["dual_g"]*(s[i]["u_cm_s"]-v) for i in faces) for s in samples]
    dm_fd=derivative(*masses,dt0,dt1)+sweep
    dq_fd=derivative(*momenta,dt0,dt1)+sweep_p
    speed=mass_speed(a,b)
    if speed is not None:
        x,y=boundary(a,speed),boundary(b,speed)
        pressure_gap=(x["pi"]-y["pi"])/(x["pi"]+y["pi"])
    return dict(inner=lo,outer=hi,inner_mach=left["mach"],outer_mach=right["mach"],
                v_mass=speed,pi_gap_mass=pressure_gap if speed is not None else None,
                inner_j=left["j"],outer_j=right["j"],inner_pi=left["pi"],outer_pi=right["pi"],
                mass_in=left["flux"],mass_out=right["flux"],mass_storage=dm,mass_fd=dm_fd,
                thrust_in=left["thrust"],thrust_out=right["thrust"],momentum_storage=dq,momentum_fd=dq_fd,
                gravity=gravity,radiation=radiation,geometry=fsum(geometry),
                mass_roundoff=mass_gap,momentum_roundoff=mom_gap,
                mass_fd_gap=relative_gap(dm_fd-dm,mass_scale),momentum_fd_gap=relative_gap(dq_fd-dq,scale))


def profiles(data,onset,n):
    def group(folder,name):
        return groupby(rows(data/f"{folder}{n}/{name}.csv"),lambda r:int(r["step"]))
    obs=[x for x in rows(onset) if x["nz"]==n]
    stride={101:1,137:2}[n]
    for x,(step,face),(other,transport) in zip(obs,group("table","faces"),group("flux","transport"),strict=True):
        if step!=other or step!=x["step"]:
            raise ValueError("Mismatched epochs")
        cells=assemble(face,transport)
        if len(cells)!=36*stride or x["rho"]!=cells[1]["rho"] or x["T_K"]!=cells[1]["T"]:
            raise ValueError("Incomplete profile or different central state")
        if stride==2 and cells[1]["radius_cm"]!=cells[2]["radius_cm"]/2:
            raise ValueError("Expected equal radial halves in the central sphere")
        if any(x[key]!=value for key,value in transition(cells,n,stride).items()):
            raise ValueError("Surface replay differs")
        yield x,cells


def central_mean(cells):
    # The coarse central sphere is divided at half its radius.
    return cells[1]["rho"] if len(cells)==36 else (cells[1]["rho"]+7*cells[2]["rho"])/8


def evaluate(data,onset,n):
    stride={101:1,137:2}[n]
    obs,grid=zip(*profiles(data,onset,n))
    markers=[locate(cells,int(x["sonic"])) for x,cells in zip(obs,grid,strict=True)]
    history,budgets=[],[]
    for k in range(1,len(obs)-1):
        cur=obs[k]
        cells=grid[k]
        j=int(cur["sonic"])
        dt0=float(time(cur)-time(obs[k-1]))
        dt1=float(time(obs[k+1])-time(cur))
        if min(dt0,dt1)<=0 or obs[k-1]["step"]+2!=obs[k+1]["step"]:
            raise ValueError("Nonconsecutive samples")
        speeds={}
        for key in markers[k]:
            pos=[m[key] for m in markers[k-1:k+2]]
            if None in pos:
                speeds[key]=None
                continue
            speeds[key]=derivative(*pos,dt0,dt1)
            if key=="sonic":
                speeds["left"]=(pos[1]-pos[0])/dt0
                speeds["right"]=(pos[2]-pos[1])/dt1
        v=speeds["sonic"]
        alternatives=[speeds[key] for key in speeds if key!="heating"]
        def mach(i,speed):
            c=cells[i]
            return (speed-c["u_cm_s"])/min(c["cs_inner"],c["cs_outer"])
        stamp=dict(nz=n,step=int(cur["step"]),sonic=j)
        history.append(dict(**stamp,rho_mean=central_mean(cells),r_Rsun=markers[k]["sonic"]/R_SUN,
                            heating_Rsun=markers[k]["heating"]/R_SUN if markers[k]["heating"] else None,
                            **{"v_"+key:s for key,s in speeds.items()},
                            inner_mach=mach(j-1,v),outer_mach=mach(j,v),
                            outer_min=mach(j,min(alternatives)),outer_max=mach(j,max(alternatives)),
                            max_inward=max(mach(i,v) for i in range(j,len(cells)+1)),
                            max_min=max(mach(i,min(alternatives)) for i in range(j,len(cells)+1)),
                            max_max=max(mach(i,max(alternatives)) for i in range(j,len(cells)+1)),
                            av_erg_s=fsum(c["heat"] for c in cells.values()),
                            av_erg_K_s=fsum(c["heat"]/c["T"] for c in cells.values())))
        for width in (stride,2*stride):
            band=ledger(grid[k-1:k+2],j-width,j+width,v,dt0,dt1)
            budgets.append(dict(**stamp,width=width,**band))
    return history,budgets


def match(history,target):
    """Interpolate continuous diagnostics in density and give both endpoint values."""
    if any(l["rho_mean"]>=r["rho_mean"] for l,r in zip(history,history[1:])):
        raise ValueError("Nonmonotone mean central density")
    for a,b in zip(history,history[1:]):
        if a["rho_mean"]<target<=b["rho_mean"]:
            w=(target-a["rho_mean"])/(b["rho_mean"]-a["rho_mean"])
            for key in ("r_Rsun","v_sonic","max_inward","heating_Rsun","av_erg_s","av_erg_K_s"):
                x,y=a[key],b[key]
                value=None if x is None or y is None else x+w*(y-x)
                yield dict(nz=a["nz"],rho_mean=target,step=a["step"],next_step=b["step"],
                           weight=w,field=key,left=x,right=y,value=value)
            return
    raise ValueError("No density bracket")


if __name__=="__main__":
    data,out=map(Path,sys.argv[1:])
    onset=data/"onset.csv"
    config=(data/"cloud101/config.toml").read_bytes()
    if config!=(data/"cloud137/config.toml").read_bytes():
        raise ValueError("Changed configuration")
    X=tomllib.loads(config.decode())["microphysics"]["x_primordial"]
    a,b=evaluate(data,onset,101)
    c,d=evaluate(data,onset,137)
    out.mkdir()
    save(out/"motion.csv",a+c)
    save(out/"budgets.csv",b+d)
    # The two decade milestones and Titan's dense-core fallback density.
    save(out/"matched.csv",(row for rho in (1e20*M_H/X,1e21*M_H/X,1e-2)
                            for history in (a,c) for row in match(history,rho)))
