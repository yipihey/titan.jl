"""Check a turbulent stop at both stages and across timestep refinements."""
from math import fsum, sqrt
from pathlib import Path
import struct
import sys

from check_compensated_exchange import check_control
from check_growth_window import trajectory
from check_thermal_grid import profiles
from cloud_ledger_balance import consistent, rows
from cloud_prefix import attributes, clock_after, pinned_provenance, recorded_span
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save, summary
from force_window import saved_frames
from refinement_cost import remaining, stamp

START, ZONE = 1103, 12  # original Run 99 sample
GAMMA = 2-sqrt(2)
B = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
C = (1-GAMMA)/(2-GAMMA)


def check_frames(root,start=START,face=ZONE+1):
    def single(x):
        return struct.unpack("f",struct.pack("f",x))[0]
    for step,epoch,frame in saved_frames(root,start,start+1,precise=True):
        _,t,s = read(checkpoint(root,step),precise=True)
        check(t==epoch,"Changed frame time")
        for i,speed in enumerate(s["w"][1:-1]):
            check(frame["parcel_speed"][i]==single(speed) and
                  frame["cv_w"][i]==single((speed+s["w"][i])/2/1e5),"Wrong face or speed units")
        yield dict(step=step,zone=face-1,**{key:frame[key][face-2] for key in
                   ("cv_w","parcel_speed","parcel_buoyancy","parcel_flux")})


def forecast(old,b,a,model):
    times = []
    for j,(x,y,z) in enumerate(zip(*old,strict=True)):
        if not 0<z<y:
            continue
        slope=(z-y)/a
        c=(slope-(y-x)/b)/(a+b) if model=="quadratic" else 0.
        v=slope+a*c
        d=v*v-4*c*z
        if d>=0 and sqrt(d)>v:
            times.append((2*z/(sqrt(d)-v),j))
    return min(times,default=(float("inf"),None))


def forecasts(step,proposal,accepted,old,current,b,a):
    stopped={j for j,(v,w) in enumerate(zip(old[-1],current,strict=True)) if v>0 and w==0}
    for model in ("linear","quadratic"):
        t,j=forecast(old,b,a,model)
        yield dict(step=step,model=model,proposal_s=proposal,accepted_s=accepted,
                   stops=len(stopped),zone=j,prediction_s=t if j is not None else None,
                   would_cap=int(t<proposal),within_step=int(t<=accepted),
                   match=int(t<=accepted and j in stopped))


def screen(root):
    # Only evaluate against the actual next endpoint. A shorter retry
    # gives no ground truth for the rest of the original proposal.
    pin=root/"pin"
    lo,hi = recorded_span(pin,1)
    check(lo+3<=hi,"Three preceding states required")
    steps=range(lo,hi+1)
    pinned_provenance(root,pin/"prefix.sha256",steps)
    dt={int(r["step"]):float(r["dt_s"]) for r in records(pin/"solver.csv")}
    speeds={}
    for k in steps:
        speeds[k]=read(checkpoint(root,k),include_h2=False)[2]["w"]
        if k<steps.start+3:
            continue
        proposal=float(attributes(checkpoint(root,k-1),"/meta/dt_next")[0])
        old=[speeds[j] for j in range(k-3,k)]
        yield from forecasts(k,proposal,dt[k],old,speeds[k],dt[k-2],dt[k-1])


def native_stepsizes(t,dt,p):
    # precision_defect.jl targets offsets from the original epoch. The
    # difference between successive offsets can differ from dt/p by an ulp.
    targets = [clock_after(t,dt*i/p) for i in range(1,p+1)]
    return [remaining(a,b) for a,b in zip([t]+targets[:-1],targets,strict=True)]


def interval(root,path,stepsizes,data,original,previous,*,face=ZONE+1):
    p=len(stepsizes)
    start = int(previous["step"])
    zone = face-1  # checkpoint velocity array uses zero-based face indices
    check(int(original["step"])==start+1 and zone>0,"Expected a single interior-face interval")
    t = stamp(previous,"time")
    goals = []
    for h in stepsizes:
        t = clock_after(t,h)
        goals.append(t)
    steps,last = trajectory(root,path,start,previous,[original],targets=goals)
    check([float(r["dt_s"]) for r in steps]==stepsizes,"Unexpected accepted steps")
    if p==1:
        check_control(root,path,steps,[original])
    check(len(data)==2*p,"Incomplete stage trace")
    cfg,_,s = read(checkpoint(root,start),precise=True)
    check(zone<len(s["w"])-1 and s["w"][zone]>0,"Expected a moving interior face")
    zero = []
    live = [0.]
    for i,h in enumerate(stepsizes,1):
        k = start+i
        elapsed0 = fsum(stepsizes[:i-1])
        tr,end = data[2*i-2:2*i]
        check(tr["history"]==s["w"][zone] and tr["start"]==end["start"] and
              tr["finish"]==end["finish"],"Wrong old speed or stored energy")
        if i>1:
            check(tr["start"]==data[2*i-3]["finish"],"Discontinuous energy")
        for r,theta,dt,weight,name,elapsed in (
                (tr,.5,GAMMA*h,1+B,"tr-only",elapsed0+GAMMA*h),
                (end,1.,C*h,1.,"trial",elapsed0+h)):
            c,_,s = read(path/f"{name}-{k}.h5",precise=True)
            check(c==cfg and (r["i"],r["step"],r["j"],r["dt"],r["theta"],r["weight"])==
                  (i,k,face,dt,theta,weight),"Changed stage or solver settings")
            speed = s["w"][zone]
            check(speed==r["speed"] and speed>=0 and r["v"]==theta*speed+(1-theta)*r["history"],
                  "Inconsistent stage speed")
            if speed==0:
                check(r["F"]>=0 and r["row"]==0,"Wrong branch at rest")
                zero.append(elapsed)
            else:
                live.append(elapsed)
            # The original row differences products before subtracting
            # the mass residual. Allow rounding in each product and sum.
            acc = fsum(r[key] for key in ("drive","cooling","drag","adv","diffusion"))
            scale = (abs(speed)+abs(r["history"])+abs(r["v"])+dt*sum(abs(r[key]) for key
                     in ("drive","cooling","drag","adv","diffusion")))
            consistent(r["F"],dt*(r["time"]-acc),scale,32)
        # The BDF2 history of M w² differs from M* (w*)². Obtain its
        # positive correction independently as a weighted variance.
        expected = B*(1+B)*tr["m0"]*tr["m1"]/end["m0"]*(tr["speed"]-tr["history"])**2
        scale = tr["m1"]*tr["speed"]**2+tr["m0"]*tr["history"]**2
        consistent(end["face"],expected,scale,16)
        check(tr["face"]==tr["total"]==0,"Correction belongs to BDF2")
    def integral(key):
        return fsum(r[key]*r["weight"]*r["dt"] for r in data)
    correction = fsum(r["face"] for r in data)
    exchange = integral("Q")+correction
    stored = data[-1]["m1"]*data[-1]["speed"]**2-data[0]["m0"]*data[0]["history"]**2
    gap = fsum((exchange,-stored,-integral("pdv"),-integral("div")))
    gas = integral("gas")-fsum(r["total"] for r in data)
    change = data[-1]["finish"]-data[0]["start"]
    global_gap = fsum((gas,change,integral("work")))
    # Budget summation allowances scale with the number of terms in the
    # original reductions, including the full turbulent inventories.
    consistent(gap,0.,abs(stored)+abs(exchange)+abs(integral("pdv"))+abs(integral("div")),16*p)
    consistent(global_gap,0.,data[0]["start"]+data[-1]["finish"],2*p*len(s["rho"]))
    check(zero and max(live)<min(zero),"Expected one transition to rest")
    result = dict(parts=p,first_dt_s=stepsizes[0],last_moving_s=max(live),first_zero_s=min(zero),
                  integrated_lum_erg=integral("lum"),
                  endpoint_lum_erg=fsum(h*r["lum"] for h,r in zip(stepsizes,data[1::2],strict=True)),
                  mix_cm2=integral("mix"),
                  correction_erg=correction,exchange_erg=exchange,stored_erg=stored,face_gap_erg=gap,
                  gas_erg=gas,turbulent_erg=change,work_erg=integral("work"),global_gap_erg=global_gap,
                  max_speed_row=max(abs(r["row"]) for r in data))
    return result,summary(path.name,steps),last


def report(root,folder,path,out,*,start=START,face=ZONE+1,parts=(1,2,4,8,16),
           native=False,predictions=True):
    pin=root/"pin"
    first,last=recorded_span(pin,1)
    check(first+3<=start+1<=last and parts and parts[0]==1 and
          all(q==2*p for p,q in zip(parts,parts[1:])),"Expected successive halvings")
    events=list(screen(root))
    previous,original=[s for s in records(pin/"solver.csv") if start<=int(s["step"])<=start+1]
    dt=float(original["dt_s"])
    t0=stamp(previous,"time")
    sizes={str(k):native_stepsizes(t0,dt,k) if native else [dt/k]*k for k in parts}
    for model in (("linear","quadratic") if predictions else ()):
        event,=[r for r in events if r["step"]==start+1 and r["model"]==model]
        check(event["zone"]==face-1 and event["match"],"Unexpected first face to stop")
        t=event["prediction_s"]
        sizes[model]=[t,remaining(clock_after(t0,t),stamp(original,"time"))]
    out.mkdir()
    save(out/"events.csv",events)
    save(out/"frames.csv",check_frames(root,start,face))
    totals,work,changes=[],[],[]
    endpoints={}
    for name,durations in sizes.items():
        group=list(rows(path/(name+".csv")))
        check(all(r["parts"]==len(durations) for r in group),"Unexpected stage grid")
        result,cost,last=interval(root,folder/name,durations,group,original,previous,face=face)
        totals.append(dict(schedule=name,**result))
        work.append(cost)
        endpoints[name]=last
    finest = str(parts[-1])
    for name in sizes:
        if name!=finest:
            changes.extend(dict(schedule=name,**r) for r in profiles(endpoints[finest],endpoints[name]))
    save(out/"energy.csv",totals)
    save(out/"work.csv",work)
    if changes:
        save(out/"profiles.csv",changes)


if __name__=="__main__":
    if sys.argv[1:2]==["--event"]:
        start,face=map(int,sys.argv[2:4])
        schedules=sys.argv[8:]
        predictions=schedules[-2:]==["linear","quadratic"]
        if predictions:
            schedules=schedules[:-2]
        report(*map(Path,sys.argv[4:8]),start=start,face=face,
               parts=tuple(map(int,schedules)),native=True,predictions=predictions)
    else:
        report(*map(Path,sys.argv[1:]))
