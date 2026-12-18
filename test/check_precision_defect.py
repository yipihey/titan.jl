"""Compare local radiation corrections at the exact clocks of two Run 99 retries."""
from itertools import groupby
from math import fsum, sqrt
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from check_thermal_grid import profiles
from check_hot_background import A_RAD, C
from compare_cloud_states import checkpoint_config, read
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def fluxes(initial,folder,steps,*,stage_files=False):
    """Average only the gas-frame IR moment, without advection or pressure work."""
    radii,old=initial["r"],initial["F_1"]
    gamma=2-sqrt(2)
    c=(1-gamma)/(2-gamma)
    terms=[[] for _ in radii]
    def from_files():
        # These are stage-only states. Their clocks do not label physical endpoints.
        for s in steps:
            step=int(s["step"])
            _,_,stage=read(folder/f"tr-only-{step}.h5",precise=True)
            check(stage["r"]==radii,"Moving stage grid")
            yield step,stage["F_1"]
    groups=from_files() if stage_files else groupby(records(folder/"stage.csv"),lambda r:int(r["step"]))
    for s,(step,chunk) in zip(steps,groups,strict=True):
        check(step==int(s["step"]),"Wrong stage step")
        _,_,state=read(folder/f"trial-{step}.h5",precise=True)
        end=state["F_1"]
        for j,(r,row) in enumerate(zip(radii,chunk,strict=True)):
            if stage_files:
                tr=row
            else:
                check(int(row["face"])==j+1 and float(row["r"])==r and
                      float(row["endpoint"])==end[j],"Wrong flux face")
                tr=float(row["tr"])
            mean=(old[j]+tr)/2
            terms[j].append(float(s["dt_s"])*((1-c)*mean+c*end[j]))
        old=end
    duration=fsum(float(s["dt_s"]) for s in steps)
    return [fsum(q)/duration for q in terms],old


def peaks(config,initial,flux,parts):
    """Locate the largest comoving flux differences and measure the local bath scale."""
    rad=checkpoint_config(config)["radiation"]
    check(rad["t_cmb"]==54.5 and rad["edges_ev"][0]==0.7551,"Unexpected IR group")
    bath=A_RAD*rad["t_cmb"]**4
    for left,right in zip(parts,parts[1:]):
        for field,a,b in zip(("mean","last"),flux[left],flux[right],strict=True):
            delta,j=max((abs(x-y),j) for j,(x,y) in enumerate(zip(a,b,strict=True)))
            check(0<j<len(a)-1,"Expected an interior maximum")
            yield dict(left=left,right=right,field=field,face=j+1,r_cm=initial["r"][j],
                       change=delta,relative=delta/max(map(abs,b)),over_c_bath=delta/(C*bath),
                       inner_initial=initial["E_1"][j-1]/bath,outer_initial=initial["E_1"][j]/bath)


def report(root,data,out,start,parts):
    pin=root/"pin"
    diag=list(records(pin/"diagnostics.csv"))
    first=int(float(diag[0]["step"]))
    pinned_provenance(root,pin/"prefix.sha256",range(start,start+3))
    previous,=[s for s in diag if float(s["step"])==start]
    t=stamp(previous,"time")
    ref=reference_window(pin,first,start+2,slice_clock=stamp(diag[0],"time"))[-2:]
    original=summary("managed",ref)
    duration=original["duration_s"]
    work=[original]
    paths={"managed":checkpoint(root,start+2)}
    diagnostics=[]
    delta=[]
    flux={}
    config,_,initial=read(checkpoint(root,start),precise=True)
    for p in parts:
        folder=data/str(p)
        goals=[clock_after(t,duration*i/p) for i in range(1,p+1)]
        steps,path=trajectory(root,folder,start,previous,ref,targets=goals)
        if p==2:
            restarted=data/"restart"/path.name
            subprocess.run(["h5diff","-q",path,restarted],check=True)
        costs=list(records(folder/"cost.csv"))
        item=summary(str(p),steps)
        flux[p]=fluxes(initial,folder,steps)
        check(item["duration_s"]==duration,"Different step duration sum")
        work.append(item)
        path_events=folder/"defect.csv"
        trials=list(records(path_events)) if path_events.exists() else []
        for s in trials:
            check(float(s["prev"])>1 and 0<float(s["step"])<=float(s["change"])<=1e-6,
                  "Invalid second correction")
        diagnostics.append(dict(parts=p,trials=len(trials),
                                gas_pass=sum(float(s["post"])<=1 for s in trials),
                                peak_before=max((float(s["prev"]) for s in trials),default=None),
                                peak_after=max((float(s["post"]) for s in trials),default=None),
                                max_error=max(float(s["err_est"]) for s in steps),
                                compile_s=fsum(float(s["compile_s"]) for s in costs),
                                peak_rss_bytes=max(int(s["peak_rss_bytes"]) for s in costs)))
        for left in ("managed",str(p//2)):
            if left in paths:
                for row in profiles(paths[left],path):
                    delta.append(dict(left=left,right=p,**row))
        paths[str(p)]=path
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"corrections.csv",diagnostics)
    save(out/"profiles.csv",delta)
    save(out/"peak.csv",peaks(config,initial,flux,parts))
    save(out/"flux.csv",(dict(face=j+1,r=r,**{f"{label}_{p}":flux[p][i][j]
                        for p in parts for i,label in enumerate(("mean","last"))})
                        for j,r in enumerate(initial["r"])))


if __name__=="__main__":
    root,second,data,out=map(Path,sys.argv[1:])
    out.mkdir()
    report(root,data/"original",out/"original",1196,(1,2,4))
    report(second,data/"later",out/"later",1240,(1,2))
