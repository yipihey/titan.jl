"""Compare a capped control, a trial and a refined trial at matched Run 92 clocks."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_hot_retries import boolean
from check_native_cloud_lw import read, require
from check_native_surface_window import solution, rows
from compare_cloud_states import compare


def verify_corrections(records,tol):
    # The final application also requires gas closure and admissible convection.
    for r in records:
        kept=boolean(r["accepted"])
        same=boolean(r["same"])
        count=int(r["count"])
        dmax,change,limit,merit,cap,initial,final=(
            float(r[k]) for k in ("dmax","change","tol","merit","cap","start","proposed"))
        require(limit==tol and 0<=dmax<=tol and 0<=change<=tol-dmax and
                0<=float(r["tr"])<=cap==max(10*tol,1e-8),"Invalid Newton tolerance")
        if kept:
            require(same and count>0 and change>0 and dmax+change<=tol and
                    0<=merit<=cap and 0<=final<initial<math.inf,"Invalid accepted correction")
        yield dict(accepted=int(kept),theta=float(r["theta"]),dt=float(r["dt"]),
                   count=count,change=change,before=initial,after=final,merit=merit)


def run(root,trial,first,last):
    configs=(("capped",1,"native"),("corrected",1,"capped1"),("corrected",2,"corrected1"))
    paths={("native",n):root/"ck"/f"ck_{n:09d}.h5" for n in range(first+1,last+1)}
    stages=read(root/"pin/h2_stages.csv")
    for name,bins,baseline in configs:
        folder=trial/name/f"bins-{bins}"
        label=name+str(bins)
        data=solution(root,folder,first,last,bins,control=False)
        for r in data:
            ref=r["reference"]
            step=r["step"]
            path=folder/f"step-{step}.h5"
            paths[label,ref]=path
            fields={x["field"]:x for x in compare(paths[baseline,ref],path)}
            if name=="capped":
                saved=sum(int(s["gmres"]) for s in stages if int(s["step"])==ref)
                require(all(x["changed"]==0 for x in fields.values()) and r["gmres"]==saved,
                        "Capped baseline differs from retained physics or work")
            # Report the thermal and LW changes independently of their different scales.
            work=[s for s in rows(folder/"steps.csv") if s["ref"]==ref]
            require(len(work)==r["accepted"],"Missing cost record")
            if name=="corrected" and bins==1:
                control=list(rows(trial/"capped/bins-1/steps.csv"))
                require([s["dt_s"] for s in work]==[s["dt_s"] for s in control if s["ref"]==ref],
                        "Unequal capped schedules")
            yield dict(run=label,ref=ref,vs=baseline,step=step,elapsed_s=r["elapsed_s"],
                       accepted=len(work),retries=r["retries"],
                       gmres=r["gmres"],
                       newton=sum(int(s["newton"]) for s in work),
                       transfers=sum(int(s["transfers"]) for s in work),
                       T=r["T"],rho=r["rho"],xH2=r["xH2"],edge=r["edge"],shock=r["shock"],
                       fixed_msun=r["fixed_msun"],force_over_g=r["force_over_g"],
                       max_dT=fields["T"]["max_abs"],max_drho_rel=fields["rho"]["max_fractional"],
                       max_dxH2=fields["x_chem_2"]["max_abs"],max_du=fields["u"]["max_abs"],
                       **{k+"_rel":fields[k]["relative_sup"] for k in ("E_2","E_3","F_2","F_3")},
                       max_coupling=r["max_coupling"],escaped_erg=r["escaped_erg"],
                       abs_imbalance=r["abs_imbalance"])


if __name__=="__main__":
    root,trial=map(Path,sys.argv[1:3])
    first,last=map(int,sys.argv[3:5])
    tol=tomllib.loads((root/"config.toml").read_text())["solver"]["newton_tol"]
    require(not (trial/"capped/corrections.csv").exists(),"Correction in control")
    adaptive="--adaptive" in sys.argv[5:]
    half="--halve" in sys.argv[5:]
    folder=trial if adaptive or half else trial/"corrected"
    proposals=list(verify_corrections(read(folder/"corrections.csv"),tol))
    if "--proposals" in sys.argv[5:]:
        result=proposals
    elif half:
        replay=Path(sys.argv[sys.argv.index("--halve")+1])/"bins-1"
        result=solution(root,trial/"bins-2",first,last,2,control=False,replay=replay)
        for r in result:
            fields=compare(replay/f"step-{r['reference']}.h5",trial/f"bins-2/step-{r['step']}.h5")
            r.update({x["field"]+"_rel":x["relative_sup"] for x in fields if x["field"] in ("E_3","F_3")})
    elif adaptive:
        result=solution(root,trial/"bins-1",first,last,1,control=False,final_only=True)
    else:
        result=list(run(root,trial,first,last))
    out=csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    out.writeheader()
    out.writerows(result)
