"""Recover the integrated surface signal from a cold cloud with known angular history."""
from decimal import localcontext
import math
from pathlib import Path
import struct
import sys

from check_cloud_ir_window import midpoint_reference
from check_radiation_trace import B, C2, GAMMA, rows, save
from cloud_ir_balance import C_LIGHT
from cloud_ir_chords import chords, stages
from cloud_ir_link import directional
from cloud_ir_profile import sources
from cloud_ir_retarded import Emission
from cloud_ir_subdivide import geometry
from cloud_prefix import clock, clock_after, pinned_provenance
from cloud_ray_balance import energy_pairs, history, ray_grid
from compare_cloud_states import read


def targets(root,last,n):
    t=(0.,0.)
    times=[]
    for k in range(1,last+1):
        i,hi,dt,lo=clock(root/"ck"/f"ck_{k:09d}.h5",precise=True)
        assert i==k and dt>0
        for _ in range(n):
            t=clock_after(t,dt/n)
            times.append(t)
        assert t==(hi,lo)
    return times


def incoming(folder,key,prior):
    assert (folder/f"old-{key}.bin").read_bytes()==b"".join(
        struct.pack(f"={len(col)}d",*col) for col in prior)


def accepted(folder,step,row,last,prior,end,trace):
    """Use only stages of the accepted attempt. Preserve rejection counts."""
    dt=float(row["dt_s"])
    if row["mode"]=="trbdf2":
        schedule=[(.5,GAMMA*dt,1+B),(1.,C2*dt,1.)]
    else:
        assert row["mode"] in ("be","be_fallback")
        schedule=[(1.,dt,1.)]
    first=last+1-len(schedule)
    incoming(folder,first,prior)
    while True:
        key,data,old=next(trace)
        assert data[0]["step"]==step
        if key>=first:
            break
    for j,(theta,h,factor) in enumerate(schedule):
        if j:
            key,data,old=next(trace)
        assert key==first+j and data[0]["step"]==step and data[0]["ok"] and not data[0]["bad"]
        assert data[0]["theta"]==theta and data[0]["dt"]==h
        reference=end if key==last else midpoint_reference(prior,folder,last)
        yield key,data,old,reference,factor*h


def audit(root,pin,folder,kind,n,last,parts):
    assert kind in ("constant","shape","fit") and n in (1,2,4)
    pinned_provenance(root,pin,range(last+1))
    initial=root/"ck/ck_000000000.h5"
    config,r,bath,shells=ray_grid(initial)
    prior=history(initial,len(shells))
    assert all(not any(col) for col in prior) and bath>0 and 1 in parts
    times=targets(root,last,n)
    trace=iter(stages(folder))
    grids={m:geometry(r,m,len(shells)) for m in parts}
    field=Emission(len(shells))
    total_emit=[]
    net=[]
    outer=[]
    rays=[]
    signed=[]
    h2=[]
    result=[]
    checks=[]
    previous=(0.,0.)
    costs=rows(folder/"cost.csv")
    for step,(item,finish,cost) in enumerate(zip(rows(folder/"sequence.csv"),rows(folder/"ends.csv"),costs,strict=True),1):
        assert int(item["step"])==int(finish["step"])==int(cost["step"])==step
        path=folder/f"trial-{step}.h5"
        cfg,t,state=read(path,precise=True)
        assert cfg==config and state["r"]==r
        goal=int(item["goal"])
        assert 1<=goal<=len(times) and previous<times[goal-1]
        assert t==clock_after(previous,float(item["dt_s"]))<=times[goal-1]
        assert t==(float(item["time_s"]),float(item["time_lo_s"]))
        assert goal==1 or times[goal-2]<=previous
        current=history(path,len(shells))
        _,pairs=energy_pairs(bath,shells,current,state["E_1"],state["ir_lo"])
        for key,data,old,expected,duration in accepted(folder,step,item,int(finish["last"]),prior,current,trace):
            assert [x["r"] for x in data]==r[1:] and data[0]["bath"]==float(bath)
            assert all(x["wt"]==1. for x in data[:-1])
            assert all(x["gain"]==1. and x["increment"]==0. for x in data)
            profile=None if kind=="constant" else sources(data,old,chords,kind)
            rec=directional(data,old,{},expected=expected,profile=profile)
            # Inherit the stage replay bound on total intensity. This
            # does not constrain relative errors of the small excess.
            assert rec["history_error"]<1e-12 and rec["negative"]==0
            length=C_LIGHT*duration
            q=[x["emit"] for x in data]
            chi=[x["chi"] for x in data]
            field.append(length,q,chi)
            total_emit.append(length*math.fsum(x["V"]*x["emit"] for x in data))
            net.append(length*math.fsum(x["V"]*(x["emit"]-x["chi"]*(x["E"]-x["bath"])) for x in data))
            outer.append(length*data[-1]["lab_c"])
            rays.append(length*data[-1]["ray_c"])
            signed.append(duration*math.fsum(x["energy_row"] for x in data))
            checks.append(dict(method=kind,bins=n,step=step,stage=key,seconds=duration,
                max_depth=max(x["tau"] for x in data[:-1]),history_error=rec["history_error"],
                min_I=rec["min_I"],low_history=min(old)+float(bath),
                raw_erg=total_emit[-1],net_erg=net[-1],surface_erg=outer[-1],
                ray_erg=rays[-1],residual_erg=signed[-1]))
        assert state["E_1"]==[x["end_E"] for x in data]
        assert state["F_1"][1:]==[x["F"] for x in data]
        prior=current
        previous=t
        h2.append(float(item["escaped_erg"]))
        if goal%n or t!=times[goal-1]:
            continue
        stored=math.fsum(float(E-bath)*x["V"] for (E,J),x in zip(pairs,data,strict=True))
        angular=math.fsum(float(J-bath)*x["V"] for (E,J),x in zip(pairs,data,strict=True))
        source=math.fsum(net)
        escaped=math.fsum(outer)
        residual=math.fsum(signed)
        for m,grid in grids.items():
            lo,hi=field.escape(grid)
            bounds=field.envelope(grid) if m==1 else (None,None)
            result.append(dict(method=kind,bins=n,parts=m,goal=goal//n,step=step,
                time_s=t[0],time_lo_s=t[1],crossings=t[0]*C_LIGHT/r[-1],
                T=state["T"][0],rho=state["rho"][0],xH2=state["x_chem_2"][0],h2_erg=math.fsum(h2),
                raw_erg=math.fsum(total_emit),net_erg=source,surface_erg=escaped,stored_erg=stored,
                ray_erg=math.fsum(rays),angular_erg=angular,residual_erg=residual,
                gap_erg=stored-source+escaped-residual,
                causal_lo=lo,causal_hi=hi,delta_lo=escaped-hi,delta_hi=escaped-lo,
                envelope_lo=bounds[0],envelope_hi=bounds[1]))
    assert next(trace,None) is None and previous==times[-1] and len(result)==last*len(parts)
    pinned_provenance(root,pin,range(last+1))
    return result,checks


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<9:
        raise RuntimeError("Expected RUN PIN TRIAL KIND BINS LAST NEW_OUT PARTS... with assertions")
    with localcontext() as ctx:
        ctx.prec=80
        result,checks=audit(*map(Path,sys.argv[1:4]),sys.argv[4],*map(int,sys.argv[5:7]),list(map(int,sys.argv[8:])))
    out=Path(sys.argv[7])
    out.mkdir()
    save(out/"escape.csv",result)
    save(out/"stages.csv",checks)
