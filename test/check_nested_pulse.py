"""Compare a shared face on two fixed z19 grids. Only use committed snapshots."""
from math import fsum, isfinite, pi
from pathlib import Path
import sys
import tomllib

from check_supported_grid import support_pair
from cloud_enthalpy import measure
from cloud_face import A_RAD
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_projection_window import records, save
from force_window import saved_frames
from refinement_cost import stamp


def history(root,last,face):
    """Rate quadrature at a fixed radius, not a parcel trajectory."""
    steps=iter(records(root/"pin/solver.csv"))
    prev=None
    travel=[]
    for step,time,f in saved_frames(root,0,last,precise=True):
        i=face-1
        rate=f["parcel_renewal"][i]
        check(isfinite(rate) and rate>=0,"Invalid renewal rate")
        if prev is None:
            check(step==0 and time==(0.,0.),"Missing initial frame")
            dt=None
        else:
            row=next(steps)
            dt=float(row["dt_s"])
            check(int(row["step"])==step and time==stamp(row,"time")==clock_after(prev[0],dt),
                  "Wrong step or time")
            travel.append((prev[1]+rate)*dt/2)
        prev=time,rate
        cold=min(range(len(f["logT"])),key=f["logT"].__getitem__)
        yield dict(step=step,time_s=time[0],time_lo_s=time[1],dt_s=dt,cold=cold+1,
                   min_K=10**f["logT"][cold],centre_K=10**f["logT"][0],
                   face=face,inner_K=10**f["logT"][i],outer_K=10**f["logT"][i+1],
                   heat=f["cv_heat"][i],outer_heat=f["cv_heat"][i+1],
                   h2_loss=f["h2_line_net"][i]/10**f["logrho"][i],
                   flux=f["parcel_flux"][i],speed=f["parcel_speed"][i],
                   deficit=f["parcel_deficit"][i],renewal=rate,travel=fsum(travel))
    check(next(steps,None) is None,"Unmatched step history")


def detail(root,row,tbath):
    k=row["step"]
    a=snapshot(root,k)
    i=row["face"]-1
    x,f=a.state,a.frame
    info=measure(a,i+1)
    power=4*pi*x["r"][i+1]**2*row["flux"]
    # Include Float32 rounding of the independently recorded face flux.
    check(abs(power-info["power_erg_s"])<=info["error_erg_s"]+abs(power)*2**-23,
          "Heat and face flux disagree")
    Ti,To=x["T"][i:i+2]
    rad=a.config["radiation"]
    check(rad["t_cmb"]==tbath==54.5 and rad["edges_ev"][0]==0.7551 and
          rad["matched_ir"] and rad["transient_ir"],"Unexpected IR setup")
    # The upper edge of group one is above 160 kT for this bath.
    bath=A_RAD*tbath**4
    excess=[fsum((hi,-bath,lo))/bath for hi,lo in zip(x["E_1"],x["ir_lo"],strict=True)]
    check(all(map(isfinite,excess)) and (k or not any(excess)),"Invalid IR contrast")
    return dict(step=k,**info,T_inner=Ti,T_outer=To,theta=f["parcel_theta"][i],
                ir_excess=excess[i],min_ir_excess=min(excess),max_ir_excess=max(excess),
                below_bath=sum(t<tbath for t in x["T"]),rad_accel=f["mom_radiation"][i],
                deficit=row["deficit"],travel=row["travel"],
                inner_heat=row["heat"],outer_heat=f["cv_heat"][i+1],
                inner_h2_loss=f["h2_line_net"][i]/x["rho"][i],
                outer_h2_loss=f["h2_line_net"][i+1]/x["rho"][i+1],
                gravity=f["mom_gravity"][i],pressure=f["mom_pressure"][i],net=f["mom_net"][i])


def report(root,out):
    coarse,fine=root/"cloud101",root/"matched202"
    (_,_,faces),_=support_pair(coarse,0,fine,0)
    check(faces[68]==136,"Mismatch at the selected face")
    out.mkdir()
    for run,face in ((coarse,68),(fine,136)):
        steps=sorted(int(path.stem[3:]) for path in (run/"ck").glob("ck_*.h5"))
        pinned_provenance(run,run/"pin/prefix.sha256",steps)
        series=list(history(run,steps[-1],face))
        save(out/(run.name+".csv"),series)
        bc=tomllib.loads((run/"boundary.toml").read_text())
        save(out/(run.name+"-samples.csv"),(detail(run,series[k],bc["T_rad_outer"]) for k in steps))


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
