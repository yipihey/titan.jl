"""Spatial experiment on the original cloud, before the first step."""
import math
from pathlib import Path
import sys
import tomllib

from check_ion_chemical_clock import chemical_controls, chemistry, compare, verify_history
from check_ion_cloud_span import first_face
from check_ion_origin import digest, original, save, table
from check_ion_origin_refine import END, surface
from check_ion_radhydro import EPS, GROUPS, SPECIES, shell_volume


def projection(input_state,start,merged,count):
    assert 1<=count<len(start) and len(merged)==len(start)-count+1
    for i,x in enumerate(merged,1):
        assert x["k"]==i
        if i>1 or count==1:
            assert x==dict(start[i+count-2],k=i)
    r=input_state["r"]
    volume=[shell_volume(r[i],r[i+1]) for i in range(count)]
    total=shell_volume(0.,r[count])
    first=merged[0]
    # Compare extensive quantities, with a forward roundoff allowance
    # for the positive sums and the EOS inversion at the final two floats.
    for key in ("rho","energy",*SPECIES):
        def density(x):
            return x["rho"]*x["energy"] if key=="energy" else x[key]
        expected=math.fsum(v*density(a) for v,a in zip(volume,start[:count],strict=True))
        assert abs(total*density(first)/expected-1)<(count+16)*EPS,key
    out={}
    for field in ("r","u",*(f"F_{g}" for g in GROUPS)):
        x=input_state[field]
        out[field]=[x[0],*x[count:]]
    for field in ("ir_lo",*(f"E_{g}" for g in GROUPS)):
        x=input_state[field]
        assert all(v==x[0] for v in x[:count])
        out[field]=x[count-1:]
    # A change of the dual volumes changes the discrete kinetic energy
    # even when velocity is homologous and every retained face is exact.
    u=out["u"]
    before=math.fsum(.25*v*start[i]["rho"]*(input_state["u"][i]**2+input_state["u"][i+1]**2)
                     for i,v in enumerate(volume))
    after=.25*total*first["rho"]*(u[0]**2+u[1]**2)
    return out,dict(mass=total*first["rho"],r=r[count],kinetic_delta=after-before,
                    thermal=total*first["rho"]*first["energy"])


def check(parent,runs,out,counts):
    initial,cfg,halo,rate,dt=original(parent/"parent/base/initial")
    ref=parent/"c10/step-1"
    start=table(ref,"start")
    profiles={}
    results=[]
    forces=[]
    diffs=[]
    for count in counts:
        name=f"r{count}"
        run=parent/"c10" if count==1 else runs/name
        merged=table(run/"step-1","start")
        snap,grid=projection(initial,start,merged,count)
        expected=tomllib.loads((ref/"checkpoint/latest.toml").read_text())["contract"]
        if count!=1:
            expected["driver"]["ion_cloud_center"]=digest(Path("test/ion_cloud_center.jl"))
            expected["center"]=count
        assert tomllib.loads((run/"step-1/checkpoint/latest.toml").read_text())["contract"]==expected
        assert table(run/"step-1","bath")==table(ref,"bath")
        bath=table(ref,"bath")[0]["E"]
        profile=[]
        history=[]
        def inspect(s,old,new,mass,halo,rows):
            path=run/f"step-{s['step']}"
            groups=table(path,"groups")
            surface(path,groups[-6],old,new,mass,bath,True)
            h=dict(run=name,step=s["step"],time=s["time"],dt=s["dt"],work=s["work"],
                   e=new[0]["e"],h2=new[0]["h2"],T=new[0]["T"],rho=new[0]["rho"],
                   L=s["L"],whole=s["whole"],**first_face(s,old,new,mass))
            history.append(h)
            if (s["time"],s["time_lo"])==(END,0.):
                for i,v in enumerate(new):
                    profile.append(dict(**chemistry(v),r=v["r"],lw=groups[6*i+2]["E"],ir=groups[6*i]["E"]))
        steps,_,_,failed,target=verify_history(run,None,snap,cfg,halo,rate,expected,
            lambda state,k:merged[k],inspect,targets=(dt,END),measure=chemical_controls)
        assert not failed and target==END and len(profile)==len(merged)
        forces.extend(history)
        profiles[name]=profile
        results.append(dict(run=name,**grid,zones=len(merged),steps=len(steps),work=sum(x["work"] for x in steps),
            initial_spacings=history[0]["gravity_spacings"],
            max_mismatch=max(abs(x["mismatch"]) for x in history),
            final_mismatch=history[-1]["mismatch"],T=profile[0]["T"],e=profile[0]["e"],h2=profile[0]["h2"],
            escaped=math.fsum(x["dt"]*x["L"] for x in history),
            whole=max(abs(x["whole"]) for x in history)))
        if count>1:
            # Compare identical exterior zones only, identified on the
            # original mesh. Report the projected centre separately.
            rows=compare({name:profile[1:],"r1":profiles["r1"][count:]},name,"r1")
            for x in rows:
                x["k"]+=count
            diffs.extend(rows)
    out.mkdir()
    for name,rows in (("summary",results),("forces",forces),("differences",diffs)):
        save(out/f"{name}.csv",rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<5:
        raise SystemExit("Expected PARENT RUNS OUTPUT COUNT... with assertions enabled")
    check(*map(Path,sys.argv[1:4]),[1,*map(int,sys.argv[4:])])
