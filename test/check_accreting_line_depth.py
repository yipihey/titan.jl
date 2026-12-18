"""Check the H2 line closure experiment on the last four quarter steps."""
from itertools import groupby
from pathlib import Path
import subprocess
import sys

from check_precision_defect import fluxes, peaks
from check_thermal_grid import profiles
from cloud_line_budget import integrate_powers
from cloud_prefix import clock_after
from cloud_spectrum import check
from compare_cloud_states import check_control, checkpoint_config, read
from compare_projection_window import records, save, summary
from refinement_cost import stamp


def compare(reference,root,out):
    config,epoch,initial=read(reference/"trial-1254.h5",precise=True)
    base=checkpoint_config(config)
    goals=list(records(reference/"sequence.csv"))[4:]
    check(len(goals)==4,"Expected four short steps")
    paths,flux,effort={},{},[]
    for factor in (1,10,100):
        folder=root/str(factor)
        steps=list(records(folder/"sequence.csv"))
        stages=list(records(folder/"balance.csv"))
        groups=groupby(stages,lambda r:int(r["step"]))
        t=epoch
        tol=base["solver"]["h2_coupling_tol"]/factor
        for i,(r,g,rad,cost,(k,pair)) in enumerate(zip(steps,goals,records(folder/"radiation.csv"),
                records(folder/"cost.csv"),groups,strict=True),1):
            check(cost["step"]==r["step"],"Unmatched timing")
            check(int(r["goal"])==i and int(r["step"])==k==1254+i and rad["step"]==g["step"]==r["step"],
                  "Wrong step")
            check(r["dt_s"]==g["dt_s"]==rad["dt_s"],"Step duration mismatch")
            dt=float(r["dt_s"])
            paths[factor]=folder/f"trial-{k}.h5"
            cfg,time,s=read(paths[factor],precise=True)
            check(time==stamp(r,"time")==stamp(g,"time")==clock_after(t,dt),"Changed physical clock")
            t=time
            if factor==1:
                check(config==cfg,"Changed reference settings")
                subprocess.run(["h5diff","-q",paths[factor],reference/paths[factor].name],check=True)
            else:
                check_control(base,checkpoint_config(cfg),lines=True)
            check(checkpoint_config(cfg)["solver"]["h2_coupling_tol"]==tol,"Wrong tolerance")
            check(s["r"]==initial["r"] and float(r["centre_K"])==s["T"][0],"Wrong endpoint")
            pair=list(pair)
            check([a["stage"] for a in pair]==["tr","bdf"],"Incomplete line stages")
            for a in pair:
                check(float(a["tol"])==tol and int(a["solves"])>0 and
                    all(0<=float(a[f])<=tol for f in ("relative","thermal")),"Line closure failed")
            for name in ("held","escaped"):
                power=[float(a[name]) for a in pair]
                check(integrate_powers("trbdf2",dt,power)==float(r[name+"_erg"]),"Unmatched power")
            r.update(mode="trbdf2",absolute_erg=rad["absolute_erg"],wall_s=cost["wall_s"])
        flux[factor]=fluxes(initial,folder,steps)
        effort.append(dict(**summary(factor,steps),tol=tol,solves=sum(int(a["solves"]) for a in stages),
            relative=max(float(a["relative"]) for a in stages),thermal=max(float(a["thermal"]) for a in stages),
            time_error=max(float(r["err_est"]) for r in steps)))
    out.mkdir()
    save(out/"results.csv",effort)
    pairs=[(1,10),(10,100),(1,100)]
    save(out/"profiles.csv",(dict(left=a,right=b,**r) for a,b in pairs
        for r in profiles(paths[a],paths[b],refine_lines=True)))
    save(out/"flux.csv",(r for pair in pairs for r in peaks(config,initial,flux,pair,interior=False)))


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
