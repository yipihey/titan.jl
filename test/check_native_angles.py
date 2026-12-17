"""Check the cost and accuracy of changed GMRES preconditioning at equal time."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_stalled_retry import compare as check_control, read, require
from check_weak_update import compare_fields


def audit(folder,model,reference,cfg):
    cost, = read(folder/"solver.csv")
    step = int(cost["step"])
    require(all(cost[k]==reference[k] for k in ("step","time_s","time_lo_s","dt_s","mode")),
            "Different physical interval")
    calls = read(folder/"returns.csv")
    linear = read(folder/"linear.csv")
    total = 0
    for i,c in enumerate(calls,1):
        directions = [d for d in linear if int(d["call"])==i]
        require(int(c["call"])==i and directions and all(
            d["theta"]==c["theta"] and d["dt"]==c["dt"] and
            1<=int(d["it"])<=int(c["niters"]) and
            (d["corrected"]=="true")==(model=="reuse" or (model=="angles" and d["fresh"]=="true"))
            for d in directions),"Linear solve mismatch")
        total += sum(int(d["iters"]) for d in directions)
        require(total==int(c["gmres"]),"Cumulative work mismatch")
    require(total==int(cost["gmres"])==sum(int(d["iters"]) for d in linear),"Unaccounted work")
    stages = read(folder/"h2_stages.csv")
    require([s["stage"] for s in stages]==["midpoint","endpoint"] and
            all(max(float(s["thermal"]),float(s["relative"]))<=cfg["h2_coupling_tol"]
                for s in stages),"Failed H2 transfer")
    last = sum(int(s["solves"]) for s in stages)
    committed = calls[-last:]
    require(all(c["converged"]=="true" for c in committed) and
            sum(int(c["niters"]) for c in committed)==int(cost["newton"]),"Changed Newton count")
    energy, = read(folder/"conservation.csv")
    ratio = abs(float(energy["imbalance"])/float(energy["flux_work"]))
    errors = read(folder/"errors.csv")
    peak = max(errors,key=lambda r:float(r["value"]))
    require(peak["value"]==cost["error_estimate"],"Time error mismatch")
    relative = [float(d["direct"])/float(d["rtol_override"]) for d in linear]
    require(all(math.isfinite(x) and x>=0 for x in relative),"Invalid direct residual")
    return dict(step=step,model=model,newton=cost["newton"],gmres=total,
                directions=len(linear),requested=sum(d["corrected"]=="true" for d in linear),
                assemblies=sum(d["fresh"]==d["corrected"]=="true" for d in linear),
                at_limit=sum(int(d["iters"])>=cfg["gmres_max_iter"] for d in linear),
                missed=sum(x>1 for x in relative),worst=max(relative),
                retries=cost["rejected_newton"],time_error=peak["value"],
                family=peak["family"],zone=peak["k"],h2=cost["h2_transfers"],
                imbalance=ratio,wall_s=cost["wall_s"])


def moments(folder,cfg):
    """Independently reduce the raw shell data for the two converged stages."""
    blocks = read(folder/"block.csv")
    shells = read(folder/"shells.csv")
    require(len(blocks)==2 and len(shells)==202,"Expected two 101-shell samples")
    for i,(record,theta) in enumerate(zip(blocks,(0.5,1.0),strict=True),1):
        rows = [r for r in shells if int(r["solve"])==i]
        require(int(record["solve"])==i and float(record["theta"])==theta
                and record["iter"]=="0" and [int(r["k"]) for r in rows]==list(range(1,102)),
                "Incomplete moment probe")
        for name,scale in (("energy","scale_E"),("flux","scale_F")):
            # The origin flux is identically zero for these reflecting runs.
            peak=max(abs(float(r[name]))/float(r[scale]) for r in rows)
            require(peak==float(record[name]),"Moment residual mismatch")
        require(min(float(r["E"]) for r in rows)>0 and
                sum(float(r["trial_E"])<=0 for r in rows)==int(record["negative"]),
                "Inconsistent LW trial energies")
        relative=max(abs(float(r["trial_E"])-float(r["E"]))/float(r["E"]) for r in rows)
        rolled={name:float(record[name]) for name in ("energy","flux","gap","bound","gas","delta")}
        require(all(math.isfinite(v) and v>=0 for v in rolled.values()),"Invalid diagnostic")
        resolved=max(rolled[k] for k in ("energy","flux","gap","delta"))<=cfg["newton_tol"]
        require((record["status"]=="resolved")==(resolved and rolled["bound"]<=1),
                "Moment verdict inconsistent")
        yield dict(model=folder.name,theta=theta,**rolled,relative_E=relative,
                   negative=record["negative"],status=record["status"])


def check(suite,pair,model):
    step = int(pair.name)
    control,trial = pair/"control",pair/model
    check_control(suite,control,step,"control")
    seed = f"ck/ck_{step-1:09d}.h5"
    subprocess.run(["h5diff","-q",control/seed,trial/seed],check=True)
    cfg = tomllib.loads((suite/"config.toml").read_text())["solver"]
    reference, = read(control/"solver.csv")
    return audit(trial,model,reference,cfg),compare_fields(control,trial,step,reference),cfg


def matched_cases(suite,batch,baseline=False):
    """Compare against the original successful attempts at the same durations."""
    cfg = tomllib.loads((suite/"config.toml").read_text())["solver"]
    original = read(suite/"solver.csv")
    stages = read(suite/"h2_stages.csv")
    for name in (("114","108") if baseline else ("warmup","108","114","109")):
        step = 109 if name=="warmup" else int(name)
        model = "control" if baseline else "reuse"
        trial = batch/name/model
        old, = [r for r in original if int(r["step"])==step]
        accepted = [r for r in stages if int(r["step"])==step]
        seed = f"ck/ck_{step-1:09d}.h5"
        subprocess.run(["h5diff","-q",suite/seed,trial/seed],check=True)
        if name=="109":
            end = "ck/ck_000000109.h5"
            subprocess.run(["h5diff","-q",batch/"warmup/reuse"/end,trial/end],check=True)
            for file in ("linear","block","errors","h2_stages","conservation","radiation_budget"):
                require(read(trial/(file+".csv"))==read(batch/"warmup/reuse"/(file+".csv")),
                        "Repeated trajectory changed")
        cost = audit(trial,model,old,cfg)
        probe = list(moments(trial,cfg))
        changes = {r["field"]:r for r in compare_fields(suite,trial,step,old)}
        if baseline:
            # The initial proposal is capped at the accepted duration.
            # Prior retry counters and subsequent proposals can differ.
            require(all(r["changed"]==0 for r in changes.values()),"Changed control state")
            require(accepted==read(trial/"h2_stages.csv"),"Different accepted attempts")
            for table in ("conservation.csv","radiation_budget.csv"):
                expected = [r for r in read(suite/table) if int(r["step"])==step]
                require(expected==read(trial/table),"Changed "+table)
        yield dict(sample=name,original_newton=old["newton"],
                   original_gmres=sum(int(r["gmres"]) for r in accepted),**cost,
                   delta=max(r["delta"] for r in probe),gas=max(r["gas"] for r in probe),
                   resolved=all(r["status"]=="resolved" for r in probe),
                   temperature=changes["T"]["max_abs"],molecular=changes["x_chem_2"]["max_abs"],
                   lw_relative=changes["E_3"]["relative_sup"])


def check_response(root):
    """Compare two solutions and the direction at unchanged control matter."""
    for step in ("108","109","114"):
        controls = root/("audit" if step=="109" else "baseline")/step/"control"
        reuse = root/"matched"/step/"reuse"
        for i in (1,2):
            def stage(folder):
                rows = [r for r in read(folder/"shells.csv") if int(r["solve"])==i]
                require([int(r["k"]) for r in rows]==list(range(1,102)), "Missing shell")
                return rows
            a,b = stage(controls), stage(reuse)
            scale = max(float(r["E"]) for r in a)
            data = dict(step=step,stage=i,peak=scale)
            for field in ("E","trial_E"):
                gap = [abs(float(x[field])-float(y["E"]))/scale for x,y in zip(a,b,strict=True)]
                data[field+"_gap"]=max(gap)
                data[field+"_shell"]=gap.index(max(gap))+1
            yield data


if __name__=="__main__":
    suite,pair = map(Path,sys.argv[1:3])
    models = ["control","angles"]+(["reuse"] if (pair/"reuse").exists() else [])
    if sys.argv[3:]==["--response"]:
        rows = list(check_response(pair))
        models = []
    elif sys.argv[3:] in (["--matched"],["--baseline"]):
        rows = list(matched_cases(suite,pair,sys.argv[3]=="--baseline"))
        models = []
    else:
        rows = []
    for model in models:
        cost,fields,cfg = check(suite,pair,model)
        if sys.argv[3:]==["--fields"]:
            if model!="control":
                rows.extend(dict(model=model,**r) for r in fields)
        elif sys.argv[3:]==["--moments"]:
            rows.extend(moments(pair/model,cfg))
        else:
            require(not sys.argv[3:],"Unexpected argument")
            rows.append(cost)
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
