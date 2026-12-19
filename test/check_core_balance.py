"""Compare pressure resolution and velocity transport on the two core grids.

Run with PYTHONPATH=test:scripts and the matching Julia environment. Reuse
the endpoint pressure reader for each fixed grid. Never advance a state.
"""
import argparse
import math
from pathlib import Path
import subprocess
import tomllib

from check_graded_clock import flows
from check_initial_pressure import steps, verify_row
from check_inner_start import GRADED, ORIGINAL
from check_mixed_support import uniform_sphere
from cloud_chemistry import M_H
from cloud_lineage import provenance
from cloud_prefix import collect, file_digest, history, pinned_provenance
from cloud_spectrum import check, checkpoint, density_crossing
from compare_cloud_forces import check_gravity, snapshot
from compare_projection_window import save


def select(root,through):
    end=tomllib.loads((root/"latest.toml").read_text())["step"]
    cfg=tomllib.loads((root/"config.toml").read_text())
    _,states=history(root/"diagnostics.csv",((k,None) for k in range(end+1)))
    check(cfg["microphysics"]["x_primordial"]==.75,"Unexpected hydrogen mass fraction")
    chosen={0:None}
    for n in range(6,through+1):
        k=density_crossing(states,cfg,n)
        check(k-1>max(chosen),"Overlapping density brackets")
        check(file_digest(checkpoint(root,k))==file_digest(root/f"milestones/primordial_nH_1e{n}.h5"),
              "Wrong milestone")
        chosen[k-1],chosen[k]=(n,"before"),(n,"after")
    return chosen


def replay(roots,work,through,tables,project):
    work.mkdir()
    args=[]
    for root in roots:
        tag=revision(root)[:8]
        chosen=select(root,through)
        pin=work/(tag+".sha256")
        pin.write_bytes(collect(root,max(chosen))["prefix.sha256"])
        args.extend((root,pin,work/(tag+".csv"),",".join(map(str,chosen))))
    subprocess.run(["julia","--startup-file=no","-t1","-O2","--compiled-modules=existing",
        "--project="+str(project),"-e",'''
        include("test/cloud_initial_pressure.jl")
        for (root,pin,out,ks) in Iterators.partition(ARGS[2:end],4)
            initial_pressure(ARGS[1],root,pin,out,parse.(Int,split(ks,',')))
        end
        ''',tables,*args],check=True)


def revision(root):
    rev=provenance(root)["git"]
    check(rev in (*ORIGINAL,*GRADED),"Unrecognized cloud")
    return rev


def local(s,i,row,flux):
    """Normalize by the inward gravity magnitude at this face."""
    v,r=s.state["u"],s.state["r"]
    gravity=-s.frame["mom_gravity"][i-1]
    check(gravity>0,"Expected inward gravity")
    mass=-v[i]*(flux[i-1]-flux[i+1])/(s.mass[i-1]+s.mass[i])
    def field(key):
        return s.frame["mom_"+key][i-1]/gravity
    pressure=row["pressure"]/gravity
    transport=field("advection")+mass/gravity
    rate=field("net")+mass/gravity
    h=v[i]/r[i]
    ref=-v[i]**2/(r[i]*gravity)
    c,_=uniform_sphere(r[i-1]/r[i],r[i+1]/r[i])
    inward=all(v[k]<0 for k in range(max(1,i-1),i+3))
    return dict(face=i,r_cm=r[i],u_cm_s=v[i],h_s=h,g_cm_s2=gravity,pressure=pressure,
                spacing=row["spacing"]/gravity,transport=transport,
                smooth=c*ref if inward else None,velocity_rate=rate,
                radiation=field("radiation"),viscosity=field("viscosity"))


def compare(x,y):
    """How much of the transport difference appears in pressure or acceleration?"""
    def delta(key):
        return x[key]-y[key]
    spacing=x["spacing"]+y["spacing"]
    return dict(other=y["face"],pressure_gap=delta("pressure"),transport_gap=delta("transport"),
                rate_gap=delta("velocity_rate"),spacing_sum=spacing,
                gap_in_spacings=delta("velocity_rate")/spacing,
                relative_slope=x["h_s"]/y["h_s"]-1 if y["h_s"] else None)


def motion(a,b,x,y,dt):
    """Change in u/r over one accepted step. Use face x gravity for both."""
    check(dt>0,"Invalid interval")
    for start,end in ((a,x),(b,y)):
        check(start["face"]==end["face"] and start["r_cm"]==end["r_cm"],"Moving grid")
    g=math.fsum((a["g_cm_s2"],x["g_cm_s2"]))/2
    factor=x["r_cm"]/(dt*g)
    def rate(row):
        return row["g_cm_s2"]*row["velocity_rate"]/row["r_cm"]
    # Compare the difference in slope derivatives with the same normalization.
    change=math.fsum((x["h_s"],-a["h_s"],-y["h_s"],b["h_s"]))
    predicted=math.fsum((rate(a),-rate(b),rate(x),-rate(y)))
    return dict(dt_s=dt,measured=(x["u_cm_s"]-a["u_cm_s"])/(dt*g),
                measured_gap=change*factor,endpoint_gap=predicted*x["r_cm"]/(2*g))


def sample(root,work,through):
    rev=revision(root)
    fine=rev in (ORIGINAL[1],GRADED[1])
    last=72 if fine else 36
    chosen=select(root,through)
    pinned_provenance(root,work/(rev[:8]+".sha256"),chosen)
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    previous={}
    for (k,bracket),(step,rows) in zip(chosen.items(),steps(work/(rev[:8]+".csv")),strict=True):
        check(k==step,"Unexpected pressure checkpoint")
        s=snapshot(root,k)
        check(len(rows)==len(s.mass)-1==(136 if fine else 100),"Unexpected grid")
        check_gravity(s,halo)
        for i,row in enumerate(rows):
            verify_row(row,i,s)
            check(i==0 or rows[i-1]["q"]==row["p"],"Adjacent pressures differ")
        n=.75*s.state["rho"][0]/M_H
        power,point=bracket or (None,"initial")
        if bracket:
            check((n>=10**power)==(point=="after"),"Incorrect density bracket")
        flux=list(flows(s.state,last+1,rev in GRADED))
        for i,j in ((1,2),(2,3),(last-1,last-2),(last,last-1),(last+1,last)):
            x,y=(local(s,f,rows[f-1],flux) for f in (i,j))
            interval=dict(dt_s=None,measured=None,measured_gap=None,endpoint_gap=None)
            if point=="before":
                previous[i]=x,y,s.time,s.time_lo
            elif point=="after":
                a,b,t,lo=previous.pop(i)
                interval=motion(a,b,x,y,math.fsum((s.time,s.time_lo,-t,-lo)))
            yield dict(solver=rev[:8],logn=power,point=point,step=k,n=n,
                       **x,**compare(x,y),**interval)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("runs",type=Path,nargs="+")
    p.add_argument("--through",type=int,choices=range(6,16),required=True)
    p.add_argument("--capture",type=Path,nargs=2,metavar=("TABLES","PROJECT"))
    args=p.parse_args()
    if len({revision(root) for root in args.runs})!=len(args.runs):
        p.error("Use one cloud per revision")
    if args.capture:
        replay(args.runs,args.work,args.through,*args.capture)
    save(args.work/"faces.csv",[r for root in args.runs for r in sample(root,args.work,args.through)])
