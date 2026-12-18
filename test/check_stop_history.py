"""Screen stop forecasts against every accepted step of a fixed-grid cloud."""
import csv
import lzma
from math import isfinite, pi
from pathlib import Path
import struct
import sys

from check_precision_convection import forecasts
from cloud_prefix import attributes, clock_after, file_digest
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save
from force_window import saved_frames
from refinement_cost import stamp


def capture(root,end,out):
    """Keep the two boundary faces implicit. The interior starts at Julia face 2."""
    steps=iter(records(root/"solver.csv"))
    with lzma.open(out,"xt",newline="") as f:
        table=csv.writer(f,lineterminator="\n")
        for k,t,frame in saved_frames(root,0,end,precise=True):
            path=checkpoint(root,k)
            digest=file_digest(path)
            cfg,epoch,s=read(path,include_h2=False,precise=True)
            stage,h,proposal=attributes(path,"/meta/step","/meta/dt","/meta/dt_next")
            check(int(stage)==k and epoch==t and file_digest(path)==digest,"Changed checkpoint")
            w=s["w"][1:-1]
            # Some accepted states have signed residual speeds. Keep them
            # exactly as recorded for the independent admissibility audit.
            check(s["w"][0]==s["w"][-1]==0,"Invalid boundary speed")
            if k==0:
                initial,r=cfg,s["r"]
                names=[str(j) for j in range(2,len(r))]
                table.writerow(["step","time_s","time_lo_s","dt_s","proposal_s","sha256"]+
                               ["w"+n for n in names]+["lum"+n for n in names])
            else:
                row=next(steps)
                check(int(row["step"])==k and stamp(row,"time")==t and
                      float(row["dt_s"])==float(h),"Different solver history")
            check(cfg==initial and s["r"]==r,"Changed grid or physics")
            packed=struct.Struct(f"<{len(w)}f")
            check(packed.unpack(packed.pack(*w))==frame["parcel_speed"][:-1],"Wrong face")
            lum=[4*pi*x*x*y for x,y in zip(r[1:-1],frame["parcel_flux"][:-1],strict=True)]
            check(all(map(isfinite,lum)),"Invalid convective luminosity")
            table.writerow([k,*t,h,proposal,digest,*w,*lum])


def samples(path):
    with lzma.open(path,"rt") as f:
        reader=csv.DictReader(f)
        size=(len(reader.fieldnames)-6)//2
        check(size>0 and len(reader.fieldnames)==6+2*size,"Bad shape")
        def field(key):
            return [0.]+[float(r[key+str(j)]) for j in range(2,size+2)]+[0.]
        for i,r in enumerate(reader):
            t,h=stamp(r,"time"),float(r["dt_s"])
            w,lum=field("w"),field("lum")
            proposal=float(r["proposal_s"])
            check(i==int(r["step"]) and len(r["sha256"])==64 and proposal>0 and
                  all(map(isfinite,[*t,h,proposal,*w,*lum])),"Invalid history")
            if i:
                check(h>0 and t==clock_after(previous,h),"Inconsistent accepted clock")
            previous=t
            yield w,lum,h,proposal


def screen(path):
    history=[]
    for k,(w,lum,h,proposal) in enumerate(samples(path)):
        if k>=3:
            old=[row[0] for row in history]
            prior=history[-1][1]
            last=old[-1]
            for r in forecasts(k,history[-1][3],h,old,w,history[1][2],history[2][2]):
                j=r["zone"]
                capped=bool(r["would_cap"])
                if not capped:
                    outcome="no_cap"
                elif not r["within_step"]:
                    outcome="beyond_accepted"
                elif r["match"]:
                    outcome="zero"
                elif w[j]<0:
                    outcome="negative"
                else:
                    outcome="moving"
                yield dict(**r,outcome=outcome,
                           w=last[j] if j is not None else None,
                           end_w=w[j] if j is not None else None,
                           lum=prior[j] if j is not None else None)
        history.append((w,lum,h,proposal))
        if len(history)>3:
            history.pop(0)


def faces(path,rows):
    # Include every actual stop, even if an earlier candidate hid it.
    selected={(r["step"],r["zone"]) for r in rows if r["would_cap"]}
    for k,(w,lum,_,_) in enumerate(samples(path)):
        if k>=3:
            for j,(a,b) in enumerate(zip(prior,w,strict=True)):
                if (k,j) in selected or (a>0 and b==0):
                    yield dict(step=k,face=j+1,w=a,end_w=b,lum=power[j],stop=int(b==0))
        prior,power=w,lum


def capture_scales(root,path,out):
    rows=list(screen(path))
    cases=iter(faces(path,rows))
    case=next(cases,None)
    def selected():
        nonlocal case
        with lzma.open(path,"rt") as f:
            history=csv.DictReader(f)
            for i,t,frame in saved_frames(root,0,rows[-1]["step"]-1,precise=True):
                row=next(history)
                check(i==int(row["step"]) and stamp(row,"time")==t,"Changed snapshot clock")
                while case and case["step"]==i+1:
                    j=case["face"]
                    speed=struct.unpack("f",struct.pack("f",case["w"]))[0]
                    check(frame["parcel_speed"][j-2]==speed,"Different face or run")
                    u,m=frame["u"],frame["cv_mach"]
                    yield dict(step=i+1,face=j,u_left=u[j-2],u_right=u[j-1],
                               mach_left=m[j-2],mach_right=m[j-1])
                    case=next(cases,None)
        check(case is None,"Missing face")
    # A fully quiet interval still needs a valid, empty observation table.
    with out.open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=("step","face","u_left","u_right",
                                                 "mach_left","mach_right"),lineterminator="\n")
        writer.writeheader()
        writer.writerows(selected())


def ratios(w,obs):
    # An estimate from the previous output only. TDC averages sound
    # speeds. The timestep estimator uses their maximum at the end.
    def speed(side):
        u,m=abs(float(obs["u_"+side])),float(obs["mach_"+side])
        check(0<u and 0<m and isfinite(u) and isfinite(m),"Missing sound speed")
        return 1e5*u/m
    left,right=speed("left"),speed("right")
    return w/(1e-5*(left+right)/2),w/max(left,right)


def report(path,scales,out):
    rows=list(screen(path))
    check(rows,"No testable steps")
    out.mkdir()
    events=[]
    for case,obs in zip(faces(path,rows),records(scales),strict=True):
        k,j=case["step"],case["face"]
        check((int(obs["step"]),int(obs["face"]))==(k,j),"Mismatched velocity samples")
        mix,mach=ratios(case["w"],obs)
        events.append(dict(**case,mix_ratio=mix,speed_over_max_cs=mach))
    if events:
        save(out/"faces.csv",events)
    scale={(r["step"],r["face"]-1):r["mix_ratio"] for r in events}
    details=[dict(**r,mix_ratio=scale[r["step"],r["zone"]]) for r in rows if r["would_cap"]]
    if details:
        save(out/"events.csv",details)
    summary=[]
    for model in ("linear","quadratic"):
        branch=[r for r in rows if r["model"]==model]
        for active in (False,True):
            eligible=[s for s in events if s["stop"] and (not active or s["mix_ratio"]>=1)]
            candidates=[r for r in details if r["model"]==model and (not active or r["mix_ratio"]>=1)]
            counts={label:sum(r["outcome"]==label for r in candidates)
                    for label in ("beyond_accepted","zero","negative","moving")}
            summary.append(dict(model=model,at_mixing_scale=int(active),steps=len(branch),
                                stop_steps=len({s["step"] for s in eligible}),stops=len(eligible),
                                caps=len(candidates),**counts))
    save(out/"summary.csv",summary)
    def negatives():
        for k,(w,lum,_,_) in enumerate(samples(path)):
            for j,v in enumerate(w):
                if v<0:
                    yield dict(step=k,face=j+1,w=v,lum=lum[j],peak_lum=max(map(abs,lum)))
    signed=list(negatives())
    if signed:
        save(out/"negative.csv",signed)


if __name__=="__main__":
    if sys.argv[1]=="capture":
        capture(Path(sys.argv[2]),int(sys.argv[3]),Path(sys.argv[4]))
    elif sys.argv[1]=="scales":
        capture_scales(*map(Path,sys.argv[2:]))
    elif sys.argv[1]=="report":
        report(*map(Path,sys.argv[2:]))
    else:
        raise SystemExit("Use capture RUN END DATA.csv.xz, scales RUN DATA.csv.xz SCALES.csv "
                         "or report DATA.csv.xz SCALES.csv OUTDIR")
