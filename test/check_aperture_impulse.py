"""Verify TR-BDF2 impulse and mechanical work against saved stages."""
from math import fsum, isfinite
from pathlib import Path
import sys

from aperture_impulse import velocity_terms
from check_aperture_viscosity import measure
from check_cloud_momentum import balance, B, C, GAMMA, FORCES
from cloud_acoustics import dual_mass
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save

WORK = ("compression","visc_heat","correction")


def reduce_step(a,b,dt):
    # Independently check the conservative stage residuals, the BDF2
    # history and its extrapolated old momentum.
    budget = balance(a,b,dt)
    tr,end = a["h"]*(1+B),b["h"]
    check((a["h"],b["h"])==(GAMMA*dt,C*dt),"Stage duration mismatch")
    def integrate(name):
        return fsum((tr*a["eval_g"]*a[name],end*b["eval_g"]*b[name]))
    impulse = {k:integrate(k) for k in (*FORCES,"gas","turb","excess_accel")}
    impulse["net"] = fsum(impulse[k] for k in FORCES)
    parts = velocity_terms(a["old_g"],a["old_u"],b["new_g"],b["new_u"],impulse)
    # Report the arithmetic remainder after subtracting the computed
    # stage residual. Recovering the old BDF momentum involves a division.
    parts["excess"] = parts.pop("excess_accel")
    parts["roundoff"] = parts["gap"]+parts["excess"]
    parts["pressure_roundoff"] = fsum((parts["pressure"],-parts["gas"],-parts["turb"]))
    parts["stage_error"] = budget["accounting_error"]*dt
    for k in WORK:
        parts[k] = fsum((tr*a[k],end*b[k]))
    return parts


def verify(row,name,step,part,k,state,before):
    check(row["name"]==name,"Trial order mismatch")
    r = {key:float(v) for key,v in row.items() if key!="name"}
    check(all(map(isfinite,r.values())) and (r["step"],r["part"],r["k"])==(step,part,k),
          "Invalid impulse sample")
    check((r["r"],r["new_u"])==(state["r"][k],state["u"][k]),"Wrong face")
    # Both codes use the same factored spherical volume.
    check(dual_mass(state,k)==r["new_g"],"Wrong dual mass")
    volume = shell_volume(state["r"][k-1],state["r"][k])
    def evaluation(field,index,scale=1.):
        new = state[field][index]*scale
        return new if part==2 else (new+before[field][index]*scale)/2
    check((r["rho"],r["u"],r["mass"])==
          (evaluation("rho",k-1),evaluation("u",k),evaluation("rho",k-1,volume)),
          "Wrong quadrature state")
    check(r["visc_heat"]>=0 and r["mass"]>0 and r["rho"]>0,"Nonphysical stress or mass")
    return r


def audit(root,trial,raw,step,faces):
    data = iter(records(raw))
    for run in measure(root,trial,step,faces[0]):
        name = run["case"]
        directory = trial/name
        _,_,initial = read(checkpoint(root,step-1),precise=True)
        before = initial
        terms = {k:[] for k in faces}
        for i,s in enumerate(records(directory/"sequence.csv"),step):
            a,b = [],[]
            for part,prefix,rows in ((1,"tr",a),(2,"trial",b)):
                _,_,state = read(directory/f"{prefix}-{i}.h5",precise=True)
                for k in faces:
                    rows.append(verify(next(data),name,i,part,k,state,before))
            for k,tr,end in zip(faces,a,b,strict=True):
                mass = dual_mass(before,k)
                check(tr["old_u"]==before["u"][k] and mass==tr["old_g"],
                      "Different stage origin")
                terms[k].append(reduce_step(tr,end,float(s["dt_s"])))
            before = state
        for k in faces:
            parts = {key:fsum(r[key] for r in terms[k]) for key in terms[k][0]}
            yield dict(case=name,face=k,steps=run["bins"],length=run["length"],
                       u0=initial["u"][k],u1=before["u"][k],**parts)
    check(next(data,None) is None,"Trailing impulse samples")


if __name__=="__main__":
    root,trial,raw,out = map(Path,sys.argv[1:5])
    step,first,last = map(int,sys.argv[5:])
    save(out,audit(root,trial,raw,step,range(first,last+1)))
