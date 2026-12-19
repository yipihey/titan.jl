"""Separate density, pressure offset and adiabatic index at a saved cloud face.

Run after verifying the nested pulse snapshots. No state is evolved.
"""
import argparse
from math import expm1, isfinite, log, log1p
from pathlib import Path

from check_cloud_replay import half_ulp32
from check_pulse_capacity import gas_constant
from cloud_face import A_RAD
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_projection_window import save


def fixed_gas(frame,i):
    """Monatomic gas at constant composition, with the Float32 storage error."""
    x,y=frame["logrho"][i:i+2]
    u,v=frame["logT"][i:i+2]
    factor=log(10)/5
    h=factor*(2*(y-x)-3*(v-u))
    error=factor*(2*(half_ulp32(x)+half_ulp32(y))+3*(half_ulp32(u)+half_ulp32(v)))
    return h,error


def numerator(h,inner,outer,gamma,offset):
    """h is the outward log density jump. Offset is uniform pressure."""
    check(min(inner,outer,gamma)>0 and offset>=0,"Invalid pressure control")
    return h-log1p((outer-inner)/(inner+offset))/gamma


def critical(h,inner,outer,gamma):
    """Nonnegative uniform pressure for a unique zero of the numerator."""
    if h==0:
        return None
    value=(outer-inner)/expm1(gamma*h)-inner
    return value if value>=0 else None


def sample(root,step,face):
    a=snapshot(root,step)
    f,x=a.frame,a.state
    i=face-1
    check(1<=face<len(x["rho"]),"Expected an interior face")
    rad=a.config["radiation"]
    check(rad["matched_ir"] and rad["transient_ir"] and rad["t_cmb"]==54.5,
          "Expected the z19 infrared bath")
    bath=A_RAD*rad["t_cmb"]**4/3
    h=log(x["rho"][i+1]/x["rho"][i])
    inner,outer=(x["rho"][j]*x["T"][j]*gas_constant(x,j) for j in (i,i+1))
    gamma=sum(f["cv_gam1"][i:i+2])/2
    drive,rate=f["parcel_drive"][i],f["parcel_renewal"][i]
    w=x["w"][face]
    check(all(map(isfinite,(h,inner,outer,gamma,drive,rate,w))) and min(rate,w)>=0,
          "Invalid parcel or thermodynamic state")
    check((w==0)==(rate==0),"Unresolved renewal rate")
    # drive = (ell/2) * N / dr_c and rate = 2w/ell.
    dr_c=0.5*(x["r"][i+2]-x["r"][i])
    native=drive*dr_c*rate/w if w else None
    def control(index,offset):
        return numerator(h,inner,outer,index,offset)
    crossing=critical(h,inner,outer,5/3)
    return dict(step=step,time_s=a.time,time_lo_s=a.time_lo,face=face,
                T_inner=x["T"][i],T_outer=x["T"][i+1],dlnrho=h,
                pressure_inner=inner,pressure_outer=outer,bath_over_inner=bath/inner,
                gamma=gamma,drive=drive,speed_cm_s=w,native=native,
                with_bath=control(gamma,bath),without_bath=control(gamma,0),
                mono_with_bath=control(5/3,bath),mono_without_bath=control(5/3,0),
                critical_over_bath=None if crossing is None else crossing/bath)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("face",type=int)
    p.add_argument("steps",type=int,nargs="+")
    args=p.parse_args()
    save(args.out,(sample(args.root,k,args.face) for k in args.steps))
