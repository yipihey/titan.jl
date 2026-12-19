"""Compare archived nested grids or monitor one fixed z19 grid through a committed step."""
import argparse
from math import fsum, isfinite, pi
from pathlib import Path
import tomllib

from abn02_initial import support_join
from check_pulse_drive import fixed_gas
from check_supported_grid import support_pair
from cloud_enthalpy import measure
from cloud_face import A_RAD
from cloud_prefix import clock_after, history as prefix_rows, pinned_provenance, valid_advance
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_projection_window import records, save
from force_window import saved_frames
from refinement_cost import stamp


def core_response(f,edge,face):
    """Inspect all shells inside the fit and only faces with both neighbours inside."""
    check(1<=face<edge<=len(f["logT"]),"Invalid core or probe")
    for key in ("logrho","logT","cv_heat","parcel_drive","parcel_flux","h2_line_net"):
        check(len(f[key])==len(f["logT"]) and all(map(isfinite,f[key][:edge])),
              "Missing or nonfinite "+key)
    rho=f["logrho"]
    drive=f["parcel_drive"]
    # Ties in the stored log density do not resolve the gradient.
    def band(positive):
        if not positive(face-1):
            return None,None
        lo=hi=face
        while lo>1 and positive(lo-2):
            lo-=1
        while hi<edge-1 and positive(hi):
            hi+=1
        return lo,hi
    lo,hi=band(lambda i: drive[i]>0)
    a,b=band(lambda i: rho[i+1]>rho[i])
    k=min(range(edge),key=f["cv_heat"].__getitem__)
    gas,error=fixed_gas(f,face-1)
    return dict(edge=edge,drive=drive[face-1],drive_first=lo,drive_last=hi,
                dlog10rho=rho[face]-rho[face-1],rise_first=a,rise_last=b,
                fixed_gas=gas,fixed_gas_rounding=error,
                peak_shell=k+1,peak_heat=f["cv_heat"][k],
                peak_h2_loss=f["h2_line_net"][k]/10**rho[k])


def history(root,last,face,*,core=None,live=False):
    """Rate quadrature at a fixed radius, not a parcel trajectory."""
    if core is not None:
        check(1<=face<core,"Invalid probe face")
    if live:
        latest=tomllib.loads((root/"latest.toml").read_text())
        check(0<=last<=latest["step"],"Uncommitted pulse history")
        _,rows=prefix_rows(root/"solver.csv",((k,None) for k in range(1,last+1)))
        steps=iter(rows)
    else:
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
            advanced=valid_advance(prev[0],time,dt) if live else time==clock_after(prev[0],dt)
            check(int(row["step"])==step and time==stamp(row,"time") and advanced,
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
                   deficit=f["parcel_deficit"][i],renewal=rate,travel=fsum(travel),
                   **(core_response(f,core,face) if core is not None else {}))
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
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--monitor",nargs=2,type=int,metavar=("FACE","LAST"),
                        help="Read a managed run through LAST and write one CSV")
    args=parser.parse_args()
    if args.monitor:
        face,last=args.monitor
        edge=support_join(args.root,snapshot(args.root,0).initial["m"])
        save(args.out,history(args.root,last,face,core=edge,live=True))
    else:
        report(args.root,args.out)
