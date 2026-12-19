"""Signed group-2 power at the already identified Run 104 optical extrema."""
from math import fsum, pi
from pathlib import Path
import sys

from check_optical_transport import checked_faces, SUN, TERMS
from cloud_spectrum import check
from compare_cloud_states import shell_volume
from compare_projection_window import save
from verification_csv import records


def secant(a,b):
    """Mean rate of stored energy change with both radiation energy words."""
    t,v,e,lo=a
    end,w,f,tail=b
    check(t<end and w==v>0,"Expected forward times on the fixed grid")
    return fsum((f,-e,tail,-lo))*v/float(end-t)


def diagnose(faces,events):
    snapshots={}
    states={}
    for step,t,k,q,f,_,row in faces:
        # Match the operation order in check_optical_phase.sample.
        power=4*pi*f["r"]*f["r"]*f["stored"]/SUN
        if row is not None:
            idx=step,k
            volume=shell_volume(q["r"][k-1],q["r"][k])
            check(idx not in states and q["r"]==grid,"Duplicate sample or changed grid")
            states[idx]=(t,volume,f["E"],q["radiation_lo"][6*(k-1)+1])
            snapshots[idx]=(prev,power,row,inner,f["tie"])
        elif not states:
            grid=q["r"]
            check(len(q["radiation_lo"])==6*(len(grid)-1),"Expected six compensated groups")
        prev=power
        inner=f["tie"]

    for event in events:
        i,k=int(event["step"]),int(event["shell"])
        left,right,row,wt0,wt1=snapshots[i,k]
        check((left,right,right-left)==tuple(float(event[key]) for key in ("inner","outer","delta")),
              "Changed event luminosities")
        rates={key:row[key]/SUN for key in TERMS}
        # Endpoint with old = new has zero storage. The negative
        # snapshot residual is the implied instantaneous storage rate.
        implied=-row["residual"]/SUN
        backward=secant(states[i-1,k],states[i,k])/SUN
        forward=secant(states[i,k],states[i+1,k])/SUN if (i+1,k) in states else None
        yield dict(event=event["event"],step=i,shell=k,delta=float(event["delta"]),
                   **rates,implied=implied,backward=backward,forward=forward,
                   emission=row["emitted"]/SUN,inner_weight=wt0,outer_weight=wt1)


if __name__=="__main__":
    source,medium,events,out=map(Path,sys.argv[1:])
    save(out,diagnose(checked_faces(source,medium,25,34),records(events)))
