"""Reconcile H₂ and gas energy for a continuous Run 104 upstream interval."""
from math import fsum, isfinite
from pathlib import Path
import sys
import tomllib

from check_central_energy import STAGES, POWERS, check_stage, integrate
from check_front_h2 import budget, validate_stage
from check_ir_mass import face_density
from check_native_surface_window import solution
from check_upstream_work import drift
from cloud_chemistry import D0_H2, M_H
from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save

SHELLS = range(31,34)
START, STOP = 2184,2199


def derivative(r):
    """dx/dt after removing the bulk transport of the stage abundance."""
    x=r["theta"]*r["fraction"]+(1-r["theta"])*r["previous_fraction"]
    return fsum((r["chemistry"],r["advection"],-x*r["inflow"],r["mixing"]))/r["eval_mass"]


def partition(a,b,full,first,last):
    """Separate endpoint precision, time sampling, mass weights and solve defects."""
    dt=last["dt_s"]
    check((a["previous_fraction"],b["fraction"])==(first["xH2"],last["xH2"])
          and last["dx_saved"]==full["change"] and a["mixing"]==b["mixing"]==0,
          "Different molecular endpoints or active mixing")
    trap=(drift(first)+drift(last))*dt/2
    check(trap==last["dx_trapezoid"],"Changed Explorer quadrature")
    # The previous endpoint is the BDF evaluation of the previous accepted
    # step. The first replayed step supplies this initial derivative.
    old=first["native"]
    native=(old+derivative(b))*dt/2
    stages=fsum(r["dt"]*w*derivative(r) for r,(_,w) in zip((a,b),STAGES,strict=True))
    rhs=fsum(full[k] for k in ("chemical","advective","mixing"))
    parts=dict(endpoint=trap,precision=native-trap,sampling=stages-native,
               weighting=rhs-stages,solver=full["residual"],mass=full["mass_term"],
               arithmetic=full["remainder"])
    consistent(fsum(parts.values()),full["change"],fsum(map(abs,parts.values())),len(parts))
    return parts


def gas_row(raw,line,state,before,k,j,i,h,weight):
    check(raw.pop("mode")=="cloud" and raw["thermal"] in ("true","false"),"Wrong gas mode")
    thermal=raw.pop("thermal")=="true"
    r={key:float(v) for key,v in raw.items()}
    check(all(map(isfinite,r.values())) and (r["n"],r["i"])==(1,i),"Wrong gas step")
    check_stage(r,state,before,k,j,h,weight)
    row=r["combined"] if thermal else r["gas"]
    check(-line["loss"]==r["h2"] and line["residual"]-row==r["replay"],
          "Mismatched held field or energy row")
    # Replaying the accepted H₂ loss adds it after gravity and group terms.
    scale=abs(r["storage"])+fsum(abs(r[key]) for key in POWERS)
    consistent(r["replay"],0.,scale,2+6*thermal)
    return r


def thermal_split(eos,r,step,k,initial_T):
    """Average both paths round the temperature vs other EOS variables rectangle."""
    check((eos["step"],eos["k"],eos["T0"],eos["T1"],eos["e00"],eos["e11"])==
          (step,k,initial_T,r["T"],r["E0"],r["e"]),"Mismatched EOS endpoints")
    m=r["mass"]
    start=m*(eos["e10"]-eos["e00"])
    end=m*(eos["e11"]-eos["e01"])
    other=m*((eos["e01"]-eos["e00"])+(eos["e11"]-eos["e10"]))/2
    thermal=(start+end)/2
    scale=m*fsum(abs(eos[key]) for key in ("e00","e10","e01","e11"))
    consistent(thermal+other,m*(r["e"]-r["E0"]),scale,4)
    return dict(temperature=thermal,other_eos=other,order_spread=abs(end-start))


def binding_split(radii,energy,fraction,binding):
    """Change of transported energy if the limiter acts on each part separately.

    Add a fixed multiple of (x - 1) before reconstruction, subtract it
    afterwards. The original mass and species fluxes stay fixed.
    """
    centres=[(a+b)/2 for a,b in zip(radii,radii[1:])]
    shifted=[e+binding*(x-1) for e,x in zip(energy,fraction,strict=True)]
    def face(i,speed):
        def reconstruct(y):
            return face_density(y,centres,radii,speed,i)
        e,x=reconstruct(energy),reconstruct(fraction)
        return e,x,reconstruct(shifted)-binding*(x-1)-e
    return face


def transport_sensitivity(face,i,r,x):
    left,a,dl=face(i,r["ulo"])
    right,b,dr=face(i+1,r["uhi"])
    lo,hi=r["flow_in"],r["flow_out"]
    check((left,right)==(r["e_left"],r["e_right"]) and
          lo*a-hi*b==x["advection"],"Face interpolation disagrees with solver")
    return (lo*dl-hi*dr)*r["h"]*r["weight"]


def audit(root,window,sample,source,out):
    trial=window/"bins-1"
    results=solution(root,trial,START,STOP,1)
    check(len(results)==STOP-START,"Incomplete control")
    _,_,before=read(checkpoint(root,START),precise=True)
    gas=iter(records(sample/"gas.csv"))
    eos=iter(rows(sample/"eos.csv"))
    stencil=iter(rows(sample/"stencil.csv"))
    cfg=tomllib.loads((root/"config.toml").read_text())
    binding=cfg["microphysics"]["x_primordial"]*D0_H2/(2*M_H)
    low,high=SHELLS.start-2,SHELLS.stop+2
    molecules=iter(rows(sample/"species.csv"))
    groups=iter(rows(sample/"groups.csv"))
    held=iter(rows(trial/"held.csv"))
    powers=iter(rows(trial/"powers.csv"))
    energies,chemistry,gap,flux=[],[],[],[]
    prior=None
    for i,(raw,ref,ledger) in enumerate(zip(records(trial/"steps.csv"),records(source),
                                           rows(trial/"conservation.csv"),strict=True),1):
        step=START+i
        dt=float(raw["dt_s"])
        end={key:float(v) for key,v in ref.items() if v}
        check(step==int(raw["step"])==end["step"]==ledger["step"] and
              end["dt_s"]==dt and end["shell"]==32,"Wrong endpoint")
        accepted={}
        nz=len(before["T"])
        for k in range(1,nz+1):
            for g in range(1,7):
                p=next(powers)
                check((p["step"],p["shell"],p["group"])==(step,k,g),"Misordered group powers")
                accepted[k,g]=(p["tr_erg_s"],p["bdf_erg_s"])
        history={k:[] for k in SHELLS}
        pair={k:[] for k in SHELLS}
        losses=[]
        for j,(factor,weight) in enumerate(STAGES,1):
            name="tr-only" if j==1 else "step"
            _,_,state=read(trial/f"{name}-{step}.h5",precise=True)
            h=factor*dt
            cells=[next(stencil) for _ in range(low,high)]
            check([(c["step"],c["j"],c["k"]) for c in cells]==
                  [(step,j,k) for k in range(low,high)],"Wrong donor stencil")
            face=binding_split(state["r"][low-1:high],[c["e"] for c in cells],
                               [c["x"] for c in cells],binding)
            prev=None
            for k in range(1,nz+1):
                line=next(held)
                check((line["step"],line["j"],line["k"])==(step,j,k),"Wrong held rate")
                losses.append(weight*h*line["loss"])
                if k not in history:
                    continue
                r=gas_row(next(gas),line,state,before,k,j,i,h,weight)
                if prev:
                    check((prev["flow_out"],prev["e_right"],prev["Fright"])==
                          (r["flow_in"],r["e_left"],r["Fleft"]),"Broken shared face")
                prev=r
                for g in range(1,7):
                    p=next(groups)
                    check((p["n"],p["i"],p["j"],p["k"],p["g"])==(1,i,j,k,g)
                          and p["residual"]==accepted[k,g][j-1],"Group residual changed")
                x=next(molecules)
                validate_stage(x,state,k,1,i,.5 if j==1 else 1.,h)
                check((x["face_in"],x["face_out"],x["mass"])==
                      (r["flow_in"],r["flow_out"],r["mass"]),"Species and gas use different flows")
                delta=transport_sensitivity(face,k-low,r,x)
                flux.append(dict(step=step,j=j,k=k,binding_erg_g=binding,
                                 advection_erg=r["advection"]*h*weight,split_minus_native_erg=delta))
                history[k].append(r)
                pair[k].append(x)
        consistent(fsum(losses),ledger["h2_held_erg"],fsum(map(abs,losses)),len(losses))
        check(end["T"]==state["T"][31] and end["xH2"]==state["x_chem_2"][31],
              "Different snapshot")
        for k in SHELLS:
            a,b=pair[k]
            check(a["previous_fraction"]==before["x_chem_2"][k-1],"Wrong starting abundance")
            _,full=budget(a,b)
            chemistry.append(dict(step=step,k=k,dt_s=dt,**full))
            work=integrate("cloud",1,k,history[k],state["r"][k]-state["r"][k-1])
            energies.append(dict(step=step,dt_s=dt,k=k,dT=state["T"][k-1]-before["T"][k-1],
                                 **thermal_split(next(eos),history[k][-1],step,k,before["T"][k-1]),
                                 **{key:work[key] for key in
                                    ("change",*POWERS,"combined","gas","rad_defect","storage_gap",
                                     "budget_gap","replay_abs","gross")}))
            if k==32:
                end["native"]=derivative(b)
                if prior:
                    gap.append(dict(step=step,dt_s=dt,change=full["change"],
                                    **partition(a,b,full,prior,end)))
                prior=end
        before=state
    for stream in (gas,eos,stencil,molecules,groups,held,powers):
        check(next(stream,None) is None,"Extra stage data")
    out.mkdir()
    save(out/"energy.csv",energies)
    save(out/"molecules.csv",chemistry)
    save(out/"quadrature.csv",gap)
    save(out/"transport.csv",flux)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
