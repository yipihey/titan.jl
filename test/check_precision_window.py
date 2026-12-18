"""Compare a free trajectory with requested outputs at all the managed clocks."""
from math import fsum
from pathlib import Path
import sys

from check_growth_window import trajectory
from check_precision_defect import fluxes, peaks
from check_thermal_grid import profiles
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import differences, read
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def matched_clocks(root,folder,ref,steps):
    """Compare only exact output times. Record subdivisions before attributing changes."""
    n=0
    for index,original in enumerate(ref,1):
        k=int(original["step"])
        goal=stamp(original,"time")
        interval=[s for s in steps if int(s["goal"])==index]
        end=interval[-1]
        n+=len(interval)
        check(stamp(end,"time")==goal,"Missed output")
        _,_,x=read(checkpoint(root,k),precise=True)
        _,_,y=read(folder/f'trial-{end["step"]}.h5',precise=True)
        low={"rho":(x["rho_lo"],y["rho_lo"]),"E_1":(x["ir_lo"],y["ir_lo"])}
        diff={f:differences(goal[0],f,x[f],y[f],low.get(f))["max_abs"]
              for f in ("T","rho","x_chem_2","u","w","F_1","E_1")}
        yield dict(step=k,candidate_step=end["step"],substeps=len(interval),extra=n-index,
                   original_dt=float(original["dt_s"]),proposal=interval[0]["proposal_s"],**diff)


def compare_window(root,data,out,first,last):
    pin=root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
    diag=list(records(pin/"diagnostics.csv"))
    base=int(float(diag[0]["step"]))
    previous,=[s for s in diag if float(s["step"])==first]
    ref=reference_window(pin,base,last,slice_clock=stamp(diag[0],"time"))[first-base:]
    check(len(ref)==last-first>0,"Incomplete baseline")
    goals=[stamp(s,"time") for s in ref]
    config,_,initial=read(checkpoint(root,first),precise=True)
    original=summary("managed",ref)
    work=[original]
    flux={}
    paths={"managed":checkpoint(root,last)}
    timing=[]
    clocks=[]
    for name,targets in (("matched",goals),("free",goals[-1:])):
        folder=data/name
        steps,path=trajectory(root,folder,first,previous,ref,targets=targets)
        if name=="matched":
            clocks=list(matched_clocks(root,folder,ref,steps))
        costs=list(records(folder/"cost.csv"))
        item=summary(name,steps)
        check(item["duration_s"]==original["duration_s"],"Changed total duration")
        work.append(item)
        paths[name]=path
        flux[name]=fluxes(initial,folder,steps,stage_files=True)
        timing.append(dict(path=name,compile_s=fsum(float(s["compile_s"]) for s in costs),
                           peak_rss_bytes=max(int(s["peak_rss_bytes"]) for s in costs),
                           thermal_trials=sum(int(s["thermal_trials"]) for s in steps),
                           thermal_accepted=sum(int(s["thermal_accepted"]) for s in steps),
                           max_estimate=max(float(s["err_est"]) for s in steps)))
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"timing.csv",timing)
    save(out/"clocks.csv",clocks)
    save(out/"profiles.csv",(dict(left=l,right=r,**x) for l,r in (
        ("managed","matched"),("matched","free"),("managed","free"))
        for x in profiles(paths[l],paths[r])))
    save(out/"peak.csv",peaks(config,initial,flux,("matched","free")))
    save(out/"flux.csv",(dict(face=j+1,r_cm=r,**{f"{name}_{key}":f[i][j] for name,f in flux.items()
                         for i,key in enumerate(("mean","end"))}) for j,r in enumerate(initial["r"])))


if __name__=="__main__":
    compare_window(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:]))
