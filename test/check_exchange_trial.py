"""Measure one original rejected proposal at a common clock with an arithmetic trial."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_cloud_growth import Window, compare_work, work
from check_cloud_retry_window import orders, path, schedule
from check_later_cloud_steps import proposed, read, require
from check_thermal_retry import measure
from cloud_prefix import clock, file_digest, pinned_provenance, valid_advance
from cloud_retry_cost import GAMMA,C2
from compare_cloud_states import compare
from native_collapse import verify_lines


def cost(ledgers,prior,cfg,*,allow_be=False):
    events=read(ledgers/"solver.csv")
    lines=read(ledgers/"h2_stages.csv")
    energy=read(ledgers/"conservation.csv")
    radiation=read(ledgers/"radiation_budget.csv")
    stages=iter(lines)
    retained=0
    for e,b,r in zip(events,energy,radiation,strict=True):
        dt=float(e["dt_s"])
        now=float(e["time_s"]),float(e["time_lo_s"])
        tr=e["mode"]=="trbdf2"
        require(tr or (allow_be and e["mode"] in ("be","be_fallback")),"Unexpected integrator")
        labels=["midpoint","endpoint"] if tr else ["endpoint"]
        pair=[next(stages,None) for _ in labels]
        require(e["step"]==b["step"] and
                all(s and s["step"]==e["step"] for s in pair) and
                [s["stage"] for s in pair]==labels and
                sum(int(s["newton"]) for s in pair)==int(e["newton"]) and
                valid_advance(prior,now,dt),"Inconsistent step")
        tol=cfg["solver"]["h2_coupling_tol"]
        if tr:
            verify_lines(pair,b,dt,tol)
        else:
            endpoint,=pair
            require(all(0<=float(endpoint[k])<=tol for k in ("thermal","relative"))
                    and all(dt*float(endpoint[k+"_erg_s"])==float(b["h2_"+k+"_erg"])
                            for k in ("held","escaped")),"Incorrect backward Euler line budget")
        peak,gross,stored=(float(r[k]) for k in ("gross_erg","absolute_erg","energy_erg"))
        require(r["step"]==e["step"] and float(r["dt_s"])==dt and
                0<=peak<=gross<math.inf and 0<stored<math.inf and
                peak/stored==float(r["relative"]),"Radiation budget mismatch")
        require(float(b["dE_tot"])+float(b["flux_work"])-float(b["src_net"])==float(b["imbalance"]),
                "Energy ledger mismatch")
        prior=now
        retained+=sum(int(s["gmres"]) for s in pair)
    require(next(stages,None) is None,"Additional stage records")
    total=sum(int(e["gmres"]) for e in events)
    return prior,dict(steps=len(events),linear=total,lost=total-retained,
                      transfers=sum(int(e["h2_transfers"]) for e in events),
                      peak_error=max(float(e["error_estimate"]) for e in events),
                      absolute_imbalance=math.fsum(abs(float(b["imbalance"])) for b in energy)/
                                         math.fsum(abs(float(b["flux_work"])) for b in energy),
                      escaped_erg=math.fsum(float(b["h2_escaped_erg"]) for b in energy),
                      absolute_radiation_erg=math.fsum(float(r["absolute_erg"]) for r in radiation),
                      peak_storage_ratio=max(float(r["relative"]) for r in radiation))


def trial_gates(trial,event,cfg):
    calls=read(trial/"returns.csv")
    gates=read(trial/"gates.csv")
    status=tomllib.loads((trial/"status.toml").read_text())
    nz=status["nz"]
    rows=[]
    require(len(gates)==2*nz*len(calls) and len(calls)==status["thermal_trials_this_process"] and
            int(calls[-1]["gmres"])==int(event["gmres"]),"Incomplete gate trace")
    for i,c in enumerate(calls):
        require(i+1==int(c["call"]) and c["converged"]=="true","Unmatched thermal trial")
        profiles=[]
        for j,phase in enumerate(("before","after")):
            off=(2*i+j)*nz
            profiles.append(measure(gates[off:off+nz],c,nz,cfg["solver"]["newton_tol"],phase))
        require(profiles[0]["failures"]>0,"Correction without a failed gas check")
        rows.append(dict(call=i+1,dt=c["dt"],theta=c["theta"],linear=int(c["gmres"]),
                         before=profiles[0]["ratio"],**profiles[1]))
    require(sum(not r["failures"] for r in rows)==status["thermal_accepted_this_process"],
            "Another check rejected the candidate")
    return rows


def audit(source,trial):
    event,=read(trial/"solver.csv")
    first=int(event["step"])-1
    last=first+2
    pinned_provenance(source,source/"pin/prefix.sha256",range(first,last+1))
    for name in ("config.toml","boundary.toml"):
        require((source/name).read_bytes()==(trial/name).read_bytes(),"Configuration mismatch")
    cfg=tomllib.loads((source/"config.toml").read_text())
    subprocess.run(["h5diff","-q",path(source,first),path(trial,first)],check=True)
    prior=clock(path(source,first),precise=True)[1::2]
    duration=proposed(path(source,first))
    original=read(source/"pin/solver.csv")
    require([int(e["step"]) for e in original]==[first+1,last] and
            [int(e["rejected_newton"]) for e in original]==[1,0] and
            all(float(e["dt_s"])*2==duration and e["rejected_error"]=="0" for e in original),
            "Expected two original half steps")
    base,old=cost(source/"pin",prior,cfg)
    now,new=cost(trial,prior,cfg)
    end=path(trial,first+1)
    require(now==clock(end,precise=True)[1::2] and base==clock(path(source,last),precise=True)[1::2],
            "History and checkpoint clocks differ")
    require(event["rejected_error"]==event["rejected_newton"]=="0" and
            float(event["dt_s"])==duration and new["lost"]==0,
            "Unexpected trial schedule")
    require(now==base,"Different endpoint")
    _,gates=accepted_trial(trial,event,cfg,duration)
    return [dict(case="original",end=last,**old),dict(case="experiment",end=last,**new)],gates


def accepted_trial(trial,event,cfg,duration):
    """Verify error terms and coupling checks on a single accepted proposal."""
    estimates=read(trial/"errors.csv")
    errors={r["family"]:float(r["value"]) for r in estimates}
    require(set(errors)=={"E","rho","T","u","w","x","y",*(f"E{i}" for i in range(1,7))}
            and len(errors)==len(estimates) and
            max(errors.values())==float(event["error_estimate"])<=1.2 and
            errors["E"]==max(errors[f"E{i}"] for i in range(1,7)),"Time error mismatch")
    gates=trial_gates(trial,event,cfg)
    start=0
    for stage,weight,theta in zip(read(trial/"h2_stages.csv"),(GAMMA,C2),(.5,1.),strict=True):
        end=start+int(stage["solves"])
        require(end<=len(gates) and all(float(r["dt"])==weight*duration and float(r["theta"])==theta
                for r in gates[start:end]) and gates[end-1]["failures"]==0 and
                gates[end-1]["linear"]-(gates[start-1]["linear"] if start else 0)==int(stage["gmres"]),
                "Wrong stage or work counts")
        start=end
    require(start==len(gates) and sum(not r["failures"] for r in gates)+2==
            int(event["h2_transfers"])+int(event["h2_reuses"]),"Missing line request")
    return errors,gates


def refined(source,study):
    first=194
    last=196
    pinned_provenance(source,source/"pin/prefix.sha256",range(first,last+1))
    _,hi,_,lo=clock(path(source,last),precise=True)
    window=Window(first,file_digest(path(source,first)),hi,("matched","half","quarter"),target_lo=lo)
    samples=[]
    for name in window.cases:
        root=study/name
        end,metrics=work(source,root,window)
        metrics.update(schedule(source,root,window,last))
        prior=clock(path(source,first),precise=True)[1::2]
        _,ledger=cost(root,prior,tomllib.loads((source/"config.toml").read_text()))
        require(metrics["linear"]==ledger["linear"] and
                metrics["absolute_imbalance"]==ledger["absolute_imbalance"],"Inconsistent cost")
        metrics.update({k:ledger[k] for k in ("absolute_radiation_erg","peak_storage_ratio")})
        samples.append((end,metrics))
    return list(compare_work(samples)),list(orders(study,first,last,coarse="matched"))


def fields(source,study):
    """Compare every radiation energy and flux at the final two-part clock."""
    prior=path(source,196)
    matched=path(study/"matched",196)
    half=path(study/"half",198)
    quarter=path(study/"quarter",202)
    for pair,a,b in (("original_matched",prior,matched),("matched_half",matched,half),
                     ("half_quarter",half,quarter)):
        for diff in compare(a,b):
            yield dict(pair=pair,**diff)


if __name__=="__main__":
    mode,source,study=sys.argv[1:]
    checks={"cost":(audit,0),"gates":(audit,1),"refined":(refined,0),"order":(refined,1)}
    if mode=="fields":
        records=list(fields(Path(source),Path(study)))
    else:
        check,index=checks[mode]
        records=check(Path(source),Path(study))[index]
    writer=csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
