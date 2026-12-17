"""Check instrumented hot-core replays against native steps and raw energy rows."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from central_h2_budget import GAMMA, B, C2
from check_native_cloud_lw import read, require
from check_weak_cloud_step import same_state
from cloud_prefix import pinned_provenance
from compare_cloud_states import read as state

GROUPS = tuple(f"g{i}" for i in range(1,7))


def boolean(s):
    require(s in ("true","false"),"Invalid boolean")
    return s=="true"


def gas_checks(samples,call,nz,dt,tol):
    peaks=[]
    for k in range(1,nz+1):
        row=next(samples,None)
        require(row and int(row["call"])==call and int(row["k"])==k,"Missing gas check")
        acoustic=float(row["acoustic"])
        energy=float(row["temperature"])
        group=[float(row[key]) for key in GROUPS]
        require(0<acoustic<math.inf and all(map(math.isfinite,group+[energy])),"Invalid energy row")
        if boolean(row["combined"]):
            # Match the solver's ordered Float64 sum, including cancellation.
            total=0.
            for value in group:
                total+=value
            energy-=total
        require(energy==float(row["gas"]) and
                boolean(row["passed"])==(abs(energy)*dt<=tol*acoustic),"Gas decision mismatch")
        peaks.append((abs(energy)*dt/acoustic,k,group,boolean(row["combined"]),
                      boolean(row["passed"]),energy,acoustic))
    return peaks


def isolated(cells,dt):
    """Reconstruct gas closure with one energy residual set to zero at fixed state."""
    return {f"without_{key}":max(abs(gas+(g[i] if combined else 0.))*dt/scale
            for _,_,g,combined,_,gas,scale in cells) for i,key in enumerate(GROUPS)}


def integrated_groups(cells,dt,budget):
    """Reproduce Julia's linear accumulation order before comparing the CSV."""
    signed=absolute=paired=0.
    groups=[0.]*6
    peak=None
    net=[0.]*6
    for shell,powers,combined_tr,combined_bdf in cells:
        gross=0.
        for i,(x,y) in enumerate(powers):
            tr=dt*GAMMA*(1+B)*x
            last=dt*C2*y
            signed+=tr+last
            net[i]+=tr+last
            amount=abs(tr)+abs(last)
            gross+=amount
            groups[i]+=amount
            paired+=(abs(tr) if combined_tr else 0.)+(abs(last) if combined_bdf else 0.)
        absolute+=gross
        if shell==int(budget["shell"]):
            peak=gross
    require(absolute>0 and (signed,absolute,peak)==tuple(float(budget[k]) for k in
            ("signed_erg","absolute_erg","gross_erg")),"Radiation quadrature mismatch")
    return absolute,paired,groups,net


def radiation_budget(mid,end,dt,budget):
    cells=((a[1],zip(a[2],b[2],strict=True),a[3],b[3]) for a,b in zip(mid,end,strict=True))
    absolute,paired,groups,_=integrated_groups(cells,dt,budget)
    return dict(absolute_erg=absolute,combined_share=paired/absolute,
                optical_share=groups[1]/absolute,lw_share=groups[2]/absolute)


def audit(root,trial):
    costs=read(trial/"solver.csv")
    first,last=int(costs[0]["step"])-1,int(costs[-1]["step"])
    pin=root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
    same_state(root,trial,first)
    nz=len(state(root/f"ck/ck_{first:09d}.h5")[2]["rho"])
    tolerance=tomllib.loads((root/"config.toml").read_text())["solver"]["newton_tol"]
    def original(name):
        return {int(r["step"]):r for r in read(pin/f"{name}.csv")}
    reference,rad=original("solver"),original("radiation_budget")
    lines={(int(r["step"]),r["stage"]):r for r in read(pin/"h2_stages.csv")}
    layout,=read(trial/"layout.csv")
    calls=read(trial/"calls.csv")
    exits=read(trial/"exits.csv")
    checks=iter(read(trial/"checks.csv"))
    require(len(calls)==len(exits)>0,"Newton exit count mismatch")
    pos=0
    for step,cost in zip(range(first+1,last+1),costs,strict=True):
        same_state(root,trial,step)
        require(cost["mode"]=="trbdf2" and all(reference[step][k]==v for k,v in cost.items()
                if k not in ("wall_s","h2_transfers","h2_reuses")),"Native decisions differ")
        dt=float(cost["dt_s"])
        work=failed=gas_retries=0
        accepted={}
        result=[]
        while pos<len(calls) and int(calls[pos]["step"])==step:
            r,exit_row=calls[pos],exits[pos]
            pos+=1
            stage=r["stage"]
            duration=float(r["dt"])
            iteration=int(r["iteration"])
            if iteration==1:
                baseline=0
            else:
                require(pos>1 and int(calls[pos-2]["iteration"])==iteration-1 and
                        calls[pos-2]["stage"]==stage,"Missing Newton solve")
                baseline=int(calls[pos-2]["gmres_stage"])
            linear=int(r["gmres_stage"])-baseline
            work+=linear
            line=int(exit_row["line"])
            passed=boolean(r["converged"])
            require(pos==int(exit_row["call"]) and passed==(line in (1136,1173))
                    and linear>=0,"Inconsistent exit")
            if int(exit_row["index"]):
                require((int(exit_row["shell"])-1)*int(layout["neqn"])+int(exit_row["row"])
                        ==int(exit_row["index"]),"Bad merit location")
            gas=zone=None
            omitted=dict.fromkeys(("without_"+k for k in GROUPS))
            if passed:
                cells=gas_checks(checks,pos,nz,duration,tolerance)
                omitted=isolated(cells,duration)
                gas,zone=max(cells,key=lambda x:x[0])[:2]
                if all(c[4] for c in cells):
                    outcome="refresh"
                    if duration==dt*dict(midpoint=GAMMA,endpoint=C2)[stage]:
                        accepted[stage]=cells
                else:
                    outcome="gas"
                    gas_retries+=1
            else:
                outcome="newton"
                failed+=1
            result.append(dict(step=step,call=pos,stage=stage,dt=duration,iteration=iteration,
                niters=int(r["niters"]),gmres=linear,outcome=outcome,line=line,
                merit_shell=exit_row["shell"],merit_row=exit_row["row"],merit=exit_row["value"],
                gas=gas,gas_shell=zone,**omitted))
        retained=held=0
        for stage,factor in (("midpoint",GAMMA),("endpoint",C2)):
            saved=lines[step,stage]
            kept=[r for r in result if r["stage"]==stage and r["dt"]==dt*factor]
            retained+=len(kept)
            held+=sum(r["outcome"]=="gas" for r in kept)
            require(len(kept)==int(saved["solves"]) and kept[-1]["outcome"]=="refresh" and
                    sum(r["niters"] for r in kept)==int(saved["newton"]) and
                    sum(r["gmres"] for r in kept)==int(saved["gmres"]),"Stage work mismatch")
        require(work==int(cost["gmres"]) and set(accepted)=={"midpoint","endpoint"},
                "Missing linear work or final stages")
        budget=radiation_budget(accepted["midpoint"],accepted["endpoint"],dt,rad[step])
        requests=sum(int(reference[step][k]) for k in ("h2_transfers","h2_reuses"))
        bound=max(0,retained+2-requests)
        require(requests>=4 and bound<=held,"Inconsistent H2 transfer counters")
        yield result,dict(step=step,attempt_retries=int(cost["rejected_newton"]),calls=len(result),
                          gmres=work,failed_newton=failed,failed_gas=gas_retries,
                          retained_held=held,h2_unrefreshed_min=bound,**budget)
    require(pos==len(calls) and next(checks,None) is None,"Extra trace rows")


if __name__=="__main__":
    samples=list(audit(Path(sys.argv[1]),Path(sys.argv[2])))
    data=([r for calls,_ in samples for r in calls] if "--calls" in sys.argv[3:] else
          [summary for _,summary in samples])
    out=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
