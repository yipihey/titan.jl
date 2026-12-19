"""An independent fixed-composition estimate for the nested-grid parcel response."""
from pathlib import Path
import sys

from cloud_chemistry import M_H,M_HE
from cloud_enthalpy import K_BOLTZ
from cloud_face import A_RAD
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_projection_window import records,save


def gas_constant(x,k):
    # Count H and He nuclei as neutral atoms. This is a scale comparison.
    p,d,h3,h4=(x[f"Y_nuc_{j}"][k] for j in range(1,5))
    return K_BOLTZ*((p+2*d)/M_H+(3*h3+4*h4)/M_HE)


def reference(x,k):
    R=gas_constant(x,k)
    T,rho=x["T"][k],x["rho"][k]
    delta=1+4*A_RAD*T**3/(3*rho*R)
    cv=1.5*R+4*A_RAD*T**3/rho
    return 2.5*R,cv+R*delta**2,delta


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
    root,table,out=map(Path,sys.argv[1:])
    save(out,(estimate(root,row) for row in records(table) if row["contrast"] and float(row["theta"])))
