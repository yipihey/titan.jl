"""Audit free controller attempts and exactly nested fixed-duration substeps."""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_cloud_growth import Window, compare_work, verify_caps, work
from check_later_cloud_steps import proposed, read, require
from cloud_prefix import attributes, clock, file_digest, pinned_provenance
from compare_cloud_states import compare

ARMS=("control","predict","half","quarter")


def path(root,n):
    return root/f"ck/ck_{n:09d}.h5"


def schedule(source,folder,window,last):
    """Verify first attempts, chronology, retained endpoints and subdivision."""
    arm=folder.name
    pieces={"half":2,"quarter":4}.get(arm,1)
    events=read(folder/"solver.csv")
    calls=read(folder/"attempts.csv")
    originals=read(source/"pin/solver.csv")
    require([int(row["step"]) for row in originals]==list(range(window.start+1,last+1)),
            "Missing source duration")
    if arm!="predict":
        require(len(events)==pieces*len(originals),"Wrong number of steps")
    before=source/window.checkpoint
    truncated=0
    for i,(s,e) in enumerate(zip(read(folder/"schedule.csv"),events,strict=True)):
        n=window.start+i+1
        proposal,cap=float(s["proposal"]),float(s["cap"])
        trial=[r for r in calls if int(r["step"])==n]
        require(n==int(s["step"])==int(e["step"]) and proposal==proposed(before) and
                0<min(proposal,cap)==float(trial[0]["dt"]),"Different first attempt")
        before=path(folder,n)
        if arm=="control":
            require(cap==proposal and all(v==originals[i][k] for k,v in e.items() if k!="wall_s"),
                    "Original solver decisions differ")
        elif arm in ("matched","half","quarter"):
            require(cap==float(originals[i//pieces]["dt_s"])/pieces==float(e["dt_s"])<=proposal
                    and len(trial)==1,"Failed exact subdivision")
            if (i+1)%pieces==0:
                ref=path(source,window.start+(i+1)//pieces)
                require(clock(before,precise=True)[1::2]==clock(ref,precise=True)[1::2],
                        "Inexact nesting")
        elif cap<proposal:
            truncated+=1
            require(i==len(events)-1 and cap==float(e["dt_s"]),"Interior schedule intervention")
    energy=read(folder/"conservation.csv")
    denom=math.fsum(abs(float(r["flux_work"])) for r in energy)
    for r,e in zip(energy,events,strict=True):
        require(r["step"]==e["step"] and float(r["dE_tot"])+float(r["flux_work"])-float(r["src_net"])
                ==float(r["imbalance"]),"Energy ledger mismatch")
    return dict(shortened=truncated,absolute_imbalance=math.fsum(abs(float(r["imbalance"])) for r in energy)/denom)


def audit(source,study,first,last,arms):
    require(tuple(arms)==ARMS[:len(arms)] and len(arms)>0 and last>first,"Invalid replay cases")
    pinned_provenance(source,source/"pin/prefix.sha256",range(first,last+1))
    n,hi,_,lo=clock(path(source,last),precise=True)
    require(n==last,"Incorrect endpoint")
    window=Window(first,file_digest(path(source,first)),hi,arms,target_lo=lo)
    samples=[]
    for arm in arms:
        root=study/arm
        end,metrics=work(source,root,window)
        if arm=="control":
            subprocess.run(["h5diff","-q",path(source,last),end],check=True)
        metrics.update(schedule(source,root,window,last))
        active=0
        if arm=="predict":
            a,b=path(source,first+1),path(root,first+1)
            require(all(d["changed"]==0 for d in compare(a,b)) and proposed(b)<proposed(a),
                    "Expected identical first solve followed by a smaller proposal")
            dt,err=attributes(source/window.checkpoint,"/controller/dt_prev","/controller/err_prev")
            active=verify_caps(root,dict(dt_s=dt,error_estimate=err))
        samples.append((end,dict(**metrics,predicted_caps=active)))
    if len(samples)<3:
        yield from (cost for _,cost in samples)
    else:
        yield from compare_work(samples)


def orders(study,first,last,coarse="control"):
    """Localize differences in the nested sequence, excluding the free predictor."""
    for n in range(first+1,last+1):
        paths=[path(study/arm,first+(n-first)*pieces)
               for arm,pieces in ((coarse,1),("half",2),("quarter",4))]
        pairs=[{d["field"]:d for d in compare(a,b)} for a,b in zip(paths,paths[1:])]
        for field in ("rho","T","u","x_chem_2","x_chem_6","E_1","E_2","E_3"):
            a,b=(p[field] for p in pairs)
            h,k=a["max_abs"],b["max_abs"]
            yield dict(step=n,field=field,full_half=h,half_quarter=k,
                       full_half_index=a["max_abs_index"],half_quarter_index=b["max_abs_index"],
                       order=math.log2(h)-math.log2(k) if h and k else None)


if __name__=="__main__":
    order=sys.argv[1:2]==["--order"]
    source,base,first,last,*cases=sys.argv[1+int(order):]
    if order:
        require(not cases,"Order requires all four runs")
    records=list(audit(Path(source),Path(base),int(first),int(last),tuple(cases) or ARMS))
    if order:
        records=list(orders(Path(base),int(first),int(last)))
    writer=csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
