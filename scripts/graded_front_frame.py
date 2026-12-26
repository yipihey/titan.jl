"""Screen a migrating sonic marker using relative inflow and mass flux across it."""
from itertools import groupby
from math import fsum, isfinite
from pathlib import Path
import sys

from compare_cloud_forces import R_SUN
from graded_crossing import crossing, samples, write
from graded_ledger import read
from graded_force_rate import flux

M_SUN = 1.98847e33


def control_volume(p,q,lo,hi,dt):
    """Separate fixed-shell continuity check between the bracketing outputs."""
    def faces(profile):
        r = [0.]+[z["r"]*R_SUN for z in profile]
        u = [0.]+[z["u"] for z in profile]
        rho = [z["rho"] for z in profile]
        return [flux(r,u,rho,k) for k in (lo,hi)]
    f,g = faces(p),faces(q)
    inner,outer = ((x+y)/2 for x,y in zip(f,g))
    storage = fsum((q[hi-1]["m"],-q[lo-1]["m"],-p[hi-1]["m"],p[lo-1]["m"]))*M_SUN/dt
    return dict(storage=storage,inner_mdot=inner,outer_mdot=outer,
                mass_defect=(storage+outer-inner)/(abs(storage)+abs(inner)+abs(outer)))


def side(z,lo,hi):
    """Shell averages of rho, rho*u and rho*c between zero-based radial faces."""
    if not 0<lo<hi<=len(z):
        raise ValueError("Missing adjacent shells")
    weights = []
    for i in range(lo,hi):
        a,b = z[i-1],z[i]
        mass = (b["r"]**3-a["r"]**3)*b["rho"]
        if not (0<mass and 0<a["r"]<b["r"] and b["cs"]>0):
            raise ValueError("Invalid gas or grid")
        weights.append((mass,mass*(a["u"]+b["u"])/2,mass*b["cs"]))
    volume = z[hi-1]["r"]**3-z[lo-1]["r"]**3
    return tuple(fsum(column)/volume for column in zip(*weights))


def state(a,b,lo,hi,w):
    # Time interpolation before taking ratios.
    rho,momentum,acoustic = (x+w*(y-x) for x,y in zip(side(a,lo,hi),side(b,lo,hi)))
    return rho,momentum/rho,acoustic/rho


def measure(inner,outer,speed):
    di,ui,ci = inner
    do,uo,co = outer
    if min(di,do,ci,co)<=0 or not all(map(isfinite,(*inner,*outer,speed))) or di==do:
        raise ValueError("Invalid or degenerate jump")
    # Inward mass flux per unit area in the marker frame.
    fi,fo = di*(speed-ui),do*(speed-uo)
    return dict(inner_mach=(speed-ui)/ci,outer_mach=(speed-uo)/co,
                inner_flux=fi,outer_flux=fo,matching_speed=(di*ui-do*uo)/(di-do))


def local_speeds(p,q,j,w,dt):
    """Implicit zero-contour velocity using each neighboring spatial slope."""
    def sonic(z,k):
        return -z[k-1]["u"]-min(z[k-1]["cs"],z[k]["cs"])
    rate = (sonic(q,j)-sonic(p,j))/dt
    for side,k in (("inside",j-1),("outside",j+1)):
        value = (1-w)*sonic(p,k)+w*sonic(q,k)
        dr = (p[k-1]["r"]-p[j-1]["r"])*R_SUN
        if value*dr<=0:
            raise ValueError("Nonmonotone sonic crossing")
        yield side,-rate*dr/value


def passage(name,folder,base,n):
    series = list(samples(folder,base/name/"work.csv",n))
    if series!=read(base/name/"samples.csv"):
        raise ValueError("Different archived passage")
    zones = {int(k):list(g) for k,g in groupby(read(folder/"zones.csv"),lambda r:r["step"])}
    marks = [crossing([r for r in series if r["face"]==j],"sonic",0.) for j in (15,16)]
    (a,b,t),(c,d,u) = marks
    distance = (c["r"]-a["r"])*R_SUN
    if not (distance>0 and c["elapsed"]>b["elapsed"]):
        raise ValueError("Markers do not move outward in disjoint time brackets")
    speeds = dict(slow=distance/(d["elapsed"]-a["elapsed"]),mean=distance/(u-t),
                  fast=distance/(c["elapsed"]-b["elapsed"]))
    for left,right,time in marks:
        w = (time-left["elapsed"])/(right["elapsed"]-left["elapsed"])
        p,q = zones[left["step"]],zones[right["step"]]
        if [z["r"] for z in p]!=[z["r"] for z in q]:
            raise ValueError("Moving mesh")
        j = left["face"]*n
        dt = right["elapsed"]-left["elapsed"]
        estimates = dict(speeds,**dict(local_speeds(p,q,j,w,dt)))
        for width in sorted({1,n,2*n}):
            inner = state(p,q,j-width,j,w)
            outer = state(p,q,j,j+width,w)
            budget = control_volume(p,q,j-width,j+width,dt)
            for label,speed in estimates.items():
                yield dict(grid=name,step=right["step"],weight=w,face=left["face"],width=width,
                           lo=p[j-width-1]["r"],radius=p[j-1]["r"],hi=p[j+width-1]["r"],
                           estimate=label,speed=speed,rho_i=inner[0],u_i=inner[1],cs_i=inner[2],
                           rho_o=outer[0],u_o=outer[1],cs_o=outer[2],**measure(inner,outer,speed),
                           **budget)


if __name__=="__main__":
    base,coarse,fine,out = map(Path,sys.argv[1:])
    rows = list(passage("coarse",coarse,base,1))+list(passage("fine",fine,base,2))
    write(out,rows)
