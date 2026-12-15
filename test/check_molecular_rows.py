"""Independent fixed-mesh H₂ and HD continuity audit of TR-BDF2 substeps.

python3 -B test/check_molecular_rows.py RUN PIN REFINEMENT ROWS STEP OUTPUT
Requires profiles from cloud_refined_h2.jl --profiles. Use a new output.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import islice, groupby
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_prefix import pinned_provenance, clock_after
from cloud_retry_cost import GAMMA, C2
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save

B=(1-GAMMA)**2/(GAMMA*(2-GAMMA))
SPECIES={"h2":"x_chem_2","hd":"x_chem_6"}


def face_values(x,r,flow):
    """Piecewise linear upwind with harmonic slopes, copying boundary cells."""
    n=len(x)
    if len(r)!=n+1 or len(flow)!=n or r[0]!=0 or any(a>=b for a,b in zip(r,r[1:])):
        raise ValueError("Invalid radial grid")
    c=[(a+b)/2 for a,b in zip(r,r[1:])]
    gradients=[(b-a)/(d-e) for a,b,e,d in zip(x,x[1:],c,c[1:])]
    slopes=[0.]
    for a,b in zip(gradients,gradients[1:]):
        slopes.append(2*a*b/(a+b) if (a>0 and b>0) or (a<0 and b<0) else 0.)
    slopes.append(0.)
    faces=[]
    for i,f in enumerate(flow):
        j=i if f>=0 or i==n-1 else i+1
        faces.append(x[j]+slopes[j]*(r[i+1]-c[j]))
    return faces


def masses(s):
    return [rho*shell_volume(a,b) for rho,a,b in zip(s["rho"],s["r"][:-1],s["r"][1:],strict=True)]


def validate_stage(rows,before,current,mid,h):
    """Validate signed BDF storage, flux and chemistry against saved states."""
    r=before["r"]
    n=len(r)-1
    if len(rows)!=n or current["r"]!=r or (mid is not None and mid["r"]!=r):
        raise ValueError("Missing shell or changed mesh")
    tr=mid is None
    mass=masses(current)
    masses_before=masses(before)
    old=masses_before
    if not tr:
        middle=masses(mid)
        old=[b+B*(b-a) for a,b in zip(old,middle,strict=True)]
    flow=[v["flow"] for v in rows]
    if rows[-1]["mix"]!=0:
        raise ValueError("Mixing through outer boundary")
    for i,v in enumerate(rows):
        if (not all(map(math.isfinite,v.values())) or v["k"]!=i+1 or
                v["theta"]!=(.5 if tr else 1.) or v["dt"]!=h or v["mix"]<0
                or v["mass"]!=mass[i] or min(old[i],mass[i])<=0
                or v["stage_mass"]!=((mass[i]+old[i])/2 if tr else mass[i])):
            raise ValueError("Inconsistent stage state")
        # Gas storage forms the difference in extended precision. With
        # fixed volumes we can evaluate it exactly over binary rationals
        # and only then round it to the precision of the rate equation.
        rho0=Fraction(before["rho"][i])
        if not tr:
            rhog=Fraction(mid["rho"][i])
            rho0=rhog+Fraction(B)*(rhog-rho0)
        dm=(Fraction(current["rho"][i])-rho0)*Fraction(shell_volume(r[i],r[i+1]))
        actual=float(dm)/h+flow[i]-(flow[i-1] if i else 0.)
        if actual!=v["mass_row"]:
            raise ValueError(f"Wrong mass continuity row at shell {i+1}, {actual} vs {v['mass_row']}")
    for name,field in SPECIES.items():
        x=current[field]
        z=[v[name] for v in rows]
        if z!=([(a+b)/2 for a,b in zip(x,before[field],strict=True)] if tr else x):
            raise ValueError("Stage abundance differs from checkpoint")
        faces=face_values(z,r,flow)
        for i,v in enumerate(rows):
            v[name+"_adv"]=flow[i]*faces[i]
            v[name+"_mix"]=-v["mix"]*(z[i+1]-z[i]) if i+1<n else 0.
            v[name+"_chem"]=v["stage_mass"]*v[name+"_rate"]
            storage=old[i]*before[field][i]
            if not tr:
                a=masses_before[i]*before[field][i]
                b=middle[i]*mid[field][i]
                storage=old[i]*((b+B*(b-a))/old[i])
            def divergence(key):
                return v[key]-(rows[i-1][key] if i else 0.)
            actual=((mass[i]*x[i]-storage)/h+divergence(name+"_adv")+
                    divergence(name+"_mix")-v[name+"_chem"])
            if actual!=v[name+"_row"]:
                raise ValueError(f"Wrong {name} continuity row at shell {i+1}, {actual} vs {v[name+'_row']}")


def totals(initial,final,stages):
    """Subtract initial abundance times mass transport, then divide by final mass."""
    mass=masses(final)
    for name,field in SPECIES.items():
        for i,x in enumerate(initial[field]):
            def integrated(key):
                return math.fsum(w*rows[i][key] for w,rows in stages)
            def inflow(key):
                return math.fsum(w*((rows[i-1][key] if i else 0.)-rows[i][key]) for w,rows in stages)
            change=final[field][i]-x
            adv=(inflow(name+"_adv")-x*inflow("flow"))/mass[i]
            mix=inflow(name+"_mix")/mass[i]
            chem=integrated(name+"_chem")/mass[i]
            residual=(integrated(name+"_row")-x*integrated("mass_row"))/mass[i]
            gap=math.fsum([change,-adv,-mix,-chem])
            # Bound reconstruction roundoff by the magnitudes before
            # cancellation. Include both faces, the BDF products, stage
            # weights and divisions (under 64 operations per stage).
            scale=1+math.fsum(abs(w)*(abs(rows[i][name+"_chem"])+abs(rows[i]["flow"])+
                    (abs(rows[i-1]["flow"]) if i else 0.)+rows[i]["mass"]/rows[i]["dt"]+
                    abs(rows[i][name+"_mix"])+(abs(rows[i-1][name+"_mix"]) if i else 0.))
                    for w,rows in stages)/mass[i]
            if not abs(gap-residual)<=64*sys.float_info.epsilon*scale:
                raise ValueError(f"Unexplained {name} budget at shell {i+1}")
            yield dict(species=name,shell=i+1,initial=x,final=final[field][i],change=change,
                       advection=adv,mixing=mix,chemistry=chem,gap=gap,residual=residual)


def exchange_projection(profiles):
    """Measure alignment with H₂ + D ↔ HD + H at primordial D/H.

    xH2 counts H nuclei, xHD counts the fraction of D nuclei in HD.
    This fixed projection only diagnoses opposite residuals. It does
    not enforce a constraint or assume D/H stays constant in a star.
    """
    doh=2.527e-5  # Titan.Composition.D_OVER_H
    for (step,parts),rows in groupby(profiles,lambda row:(row["step"],row["bins"])):
        by_species={name:list(items) for name,items in groupby(rows,lambda row:row["species"])}
        pairs=list(zip(by_species["h2"],by_species["hd"],strict=True))
        if any(a["shell"]!=b["shell"] for a,b in pairs):
            raise ValueError("Mismatched species profiles")
        def peak(term):
            return max(abs(term(a["residual"],b["residual"])) for a,b in pairs)
        yield dict(step=step,bins=parts,reference_doh=doh,
                   peak_h2=peak(lambda h,d:h),peak_hd=peak(lambda h,d:d),
                   peak_combined=peak(lambda h,d:h+2*doh*d))


def audit(root,pin,folder,stage_dir,step,out):
    pinned_provenance(root,pin,[step-1,step])
    reference=root/"ck"/f"ck_{step:09d}.h5"
    subprocess.run(["h5diff","-q",reference,folder/"bins-1.h5"],check=True)
    cfg,start,initial=read(root/"ck"/f"ck_{step-1:09d}.h5",precise=True)
    _,goal,_=read(reference,precise=True)
    table=iter(records(stage_dir/f"{step}-molecules.csv"))
    runs=defaultdict(list)
    for r in records(folder/"stage-energy.csv"):
        runs[int(r["bins"])].append(r)
    if list(runs)!=[1,2,4]:
        raise ValueError("Expected full, halves and quarters")
    epochs=[]
    profiles=[]
    for parts,series in runs.items():
        before=initial
        clock=start
        stages=[]
        for i,record in enumerate(series,1):
            dt=float(record["dt_used"])
            if not dt>0 or int(record["seq"])!=i or int(record["step"])!=step:
                raise ValueError("Wrong step")
            stem=folder/f"bins-{parts}-step-{i}"
            a,_,mid=read(Path(str(stem)+"-tr-only.h5"),precise=True)
            b,t,after=read(Path(str(stem)+"-end.h5"),precise=True)
            if a!=cfg or b!=cfg or clock_after(clock,dt)!=t or not clock<t<=goal:
                raise ValueError("Wrong clock or inputs")
            for state,previous,factor,weight in ((mid,None,GAMMA,1+B),(after,mid,C2,1.)):
                rows=[{k:float(x) for k,x in v.items()} for v in islice(table,len(after["rho"]))]
                if any((r["step"],r["bins"],r["i"])!=(step,parts,i) for r in rows):
                    raise ValueError("Wrong stage order")
                validate_stage(rows,before,state,previous,dt*factor)
                stages.append((dt*factor*weight,rows))
                loss=next((j for j,r in enumerate(rows) if r["h2_rate"]>=0),len(rows))
                epochs.append(dict(step=step,bins=parts,seq=i,theta=rows[0]["theta"],
                    offset=math.fsum([clock[0],clock[1],-start[0],-start[1],
                                     dt*GAMMA/2 if previous is None else dt]),
                    centre_h2_rate=rows[0]["h2_rate"],centre_hd_rate=rows[0]["hd_rate"],
                    loss_shells=loss,loss_outer_cm=state["r"][loss]))
            clock,before=t,after
        if clock!=goal:
            raise ValueError("Incomplete physical interval")
        profiles.extend(dict(step=step,bins=parts,**x) for x in totals(initial,before,stages))
    if next(table,None) is not None:
        raise ValueError("Unused stage rows")
    out.mkdir()
    save(out/"stages.csv",epochs)
    save(out/"profiles.csv",profiles)
    save(out/"exchange.csv",exchange_projection(profiles))


if __name__=="__main__":
    if len(sys.argv)!=7:
        raise SystemExit(__doc__)
    audit(*map(Path,sys.argv[1:5]),int(sys.argv[5]),Path(sys.argv[6]))
