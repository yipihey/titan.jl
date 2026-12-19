"""Compare neutral gas and equilibrium parcel coefficients in a verified slice."""
import argparse
from math import isfinite
from pathlib import Path

from cloud_chemistry import M_H,M_HE
from cloud_enthalpy import K_BOLTZ
from cloud_face import A_RAD
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_projection_window import records,save


def gas_constant(x,k):
    # Count H and He nuclei as neutral atoms. This is a scale comparison.
    p,d,h3,h4=(x[f"Y_nuc_{j}"][k] for j in range(1,5))
    return K_BOLTZ*((p+2*d)/M_H+(3*h3+4*h4)/M_HE)


def reference(x,k):
    return neutral(gas_constant(x,k),x["T"][k],x["rho"][k])


def neutral(R,T,rho):
    check(all(v>0 and isfinite(v) for v in (R,T,rho)),"Invalid neutral state")
    delta=1+4*A_RAD*T**3/(3*rho*R)
    cv=1.5*R+4*A_RAD*T**3/rho
    return 2.5*R,cv+R*delta**2,delta


def exchange_slope(temperature,rho,mass,constants):
    """Vary only mean T times mean c_P over mean delta at fixed density.

    Transfer neutral gas energy from inner to outer. The independent
    variable is the inner temperature drop in K. Freeze the parcel speed
    and density deficit, so this derivative isolates one factor in F.
    """
    check(len(mass)==2 and all(v>0 and isfinite(v) for v in mass),"Invalid shell mass")
    left,right=(neutral(R,T,d) for R,T,d in zip(constants,temperature,rho,strict=True))
    gain=mass[0]*constants[0]/(mass[1]*constants[1])
    _,cp,delta=(a+b for a,b in zip(left,right,strict=True))
    factor=sum(temperature)*cp/(2*delta)
    dcp=ddelta=0.
    for R,T,cell,slope in zip(constants,temperature,(left,right),(-1.,gain),strict=True):
        change=3*(cell[2]-1)*slope/T
        ddelta+=change
        dcp+=R*(3+2*cell[2])*change
    dt=(gain-1)/sum(temperature)
    return dict(gain=gain,factor=factor,outer_cp_share=right[1]/cp,temperature_term=dt,
                capacity_term=dcp/cp,expansion_term=-ddelta/delta,slope=dt+dcp/cp-ddelta/delta)


def response(s,step,face):
    check(1<=face<len(s.mass) and s.config["convection"]["enabled"],"Invalid parcel face")
    i=face-1
    x,f=s.state,s.frame
    pair=slice(i,face+1)
    temp,rho=x["T"][pair],x["rho"][pair]
    result=exchange_slope(temp,rho,s.mass[pair],[gas_constant(x,j) for j in (i,face)])
    speed=x["w"][face]
    deficit=f["parcel_deficit"][i]
    flux=f["parcel_flux"][i]
    reference_flux=sum(rho)/2*speed*deficit*result["factor"]
    check(all(map(isfinite,(*result.values(),flux,reference_flux))),"Invalid face response")
    return dict(step=step,time_s=s.time,time_lo_s=s.time_lo,face=face,T_inner=temp[0],
                T_outer=temp[1],speed=speed,drive=f["parcel_drive"][i],
                loss=f["parcel_loss"][i],deficit=deficit,flux=flux,
                reference_flux=reference_flux,**result)


def estimate(root,row):
    step=int(row["step"])
    i=int(row["face"])-1
    x=snapshot(root,step).state
    check(x["r"][i+1]==float(row["radius_cm"]) and x["w"][i+1]==float(row["speed_cm_s"]),
          "Different snapshot")
    left,right=reference(x,i),reference(x,i+1)
    gas,lte,delta=[(a+b)/2 for a,b in zip(left,right,strict=True)]
    rho=sum(x["rho"][i:i+2])/2
    T=sum(x["T"][i:i+2])/2
    theta=float(row["theta"])
    cp=float(row["contrast"])/(rho*T*theta)
    expansion=float(row["deficit"])/theta
    return dict(step=step,cp_measured=cp,cp_gas=gas,cp_lte=lte,
                cp_ratio=cp/lte,delta_measured=expansion,delta_lte=delta,
                delta_ratio=expansion/delta)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("table",type=Path,nargs="?",help="Face samples for heat capacity inversion")
    parser.add_argument("out",type=Path)
    parser.add_argument("--exchange",type=int,nargs="+",metavar="N",
                        help="Use FACE followed by one or more steps for the exchange derivative")
    args=parser.parse_args()
    if args.exchange:
        face,*steps=args.exchange
        if not steps or args.table or min(steps)<0:
            parser.error("Use ROOT OUT --exchange FACE STEP [STEP ...]")
        pinned_provenance(args.root,args.root/"pin/prefix.sha256",[0,*steps])
        save(args.out,(response(snapshot(args.root,k),k,face) for k in steps))
    elif args.table:
        save(args.out,(estimate(args.root,row) for row in records(args.table)
                       if row["contrast"] and float(row["theta"])))
    else:
        parser.error("Provide a sample table or --exchange")
