"""Compare uninterrupted, freely proposed H₂ steps on identical two-part clocks."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_later_cloud_steps import measure, proposed, read, require, rows
from check_line_history import initial, check_estimate, check_trace
from cloud_prefix import clock, file_digest, pinned_provenance, valid_advance
from compare_cloud_states import differences
from native_collapse import verify_lines


def record(root,n,cfg,previous):
    now,state,m=measure(root,n,cfg)
    k,t,dt,lo=clock(root/f"ck/ck_{n:09d}.h5",precise=True)
    event,=rows(root,"solver",n)
    energy,=rows(root,"conservation",n)
    rad,=rows(root,"radiation_budget",n)
    stages=rows(root,"h2_stages",n)
    require(k==n and now==(t,lo) and valid_advance(previous,now,dt)
            and dt==m["dt_s"]==proposed(root/f"ck/ck_{n-1:09d}.h5")
            and float(rad["dt_s"])==dt and event["mode"]=="trbdf2"
            and not m["retries"],"Expected a free TR-BDF2 step")
    verify_lines(stages,energy,dt,cfg["solver"]["h2_coupling_tol"])
    delta,work,src,imb,line,held=(float(energy[key]) for key in
        ("dE_tot","flux_work","src_net","imbalance","h2_escaped_erg","h2_held_erg"))
    require(delta+work-src==imb,"Inconsistent energy ledger")
    return now,state,stages,dict(**m,solves=sum(int(x["solves"]) for x in stages),
        work_erg=work,imbalance_erg=imb,escaped_erg=line,refresh_erg=line-held,
        remainder_erg=math.fsum((imb,-line,held)),radiation_absolute_erg=rad["absolute_erg"])


def check(source,pin,run,first,last,arm):
    depth,refine=map(int,arm.split("x"))
    require(first<last and min(depth,refine)>0,"Invalid comparison")
    pinned_provenance(source,pin,range(first,last+1))
    digests=dict(reversed(x.split("  ",1)) for x in pin.read_text().splitlines())
    for name in ("solver","h2_stages","conservation","radiation_budget"):
        path=source/(name+".csv")
        require(file_digest(path)==digests[path.name],"Changed source ledger")
    base=tomllib.loads((source/"config.toml").read_text())
    start=f"ck/ck_{first:09d}.h5"
    cfg,tol=initial(source,run,base,start,refine)
    k,t,_,lo=clock(source/start,precise=True)
    require(k==first,"Wrong start")
    previous=t,lo
    steps=range(first+1,last+1)
    for name in ("schedule","attempts","solver"):
        require([int(r["step"]) for r in read(run/(name+".csv"))]==list(steps),"Changed schedule")
    for n in steps:
        now,x,_,a=record(source,n,base,previous)
        end,y,stages,b=record(run,n,cfg,previous)
        s,=rows(run,"schedule",n)
        require(s["reached"]=="true" and int(s["ref"])==n and s["arm"]==arm and now==end
                and float(s["cap"])==float(s["proposal"])==a["dt_s"]==b["dt_s"],
                "Different time partition or active cap")
        attempt,=rows(run,"attempts",n)
        check_estimate(attempt,b,b["dt_s"])
        methods=check_trace(rows(run,"iterations",n),stages,tol,depth)
        require(x.keys()==y.keys() and x["r"]==y["r"],"Changed grid or state layout")
        gap={key:differences(now[0],key,x[key],y[key]) for key in ("rho","T","u","E_3","x_chem_2","x_chem_6")}
        yield dict(run="source",**a)
        yield dict(run=arm,**b,limiter=attempt["limiter"],zone=attempt["zone"],
                   lw_error=attempt["lw"],anderson=methods,
                   T_relative=gap["T"]["max_fractional"],rho_relative=gap["rho"]["max_fractional"],
                   xH2_abs=gap["x_chem_2"]["max_abs"],xHD_abs=gap["x_chem_6"]["max_abs"],
                   velocity_cm_s=gap["u"]["max_abs"],lw_relative=gap["E_3"]["relative_sup"])
        previous=now


if __name__=="__main__":
    _,source,pin,run,first,last,arm=sys.argv
    data=list(check(Path(source),Path(pin),Path(run),int(first),int(last),arm))
    writer=csv.DictWriter(sys.stdout,fieldnames=data[-1],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
