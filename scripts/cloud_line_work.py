"""Attribute H₂ work using a checked cloud prefix and paired line replays.

Usage: cloud_line_work.py PREFIX FIRST LAST OUT [PAIRS CONFIG]
The optional PAIRS directory is produced by cloud_line_iteration.jl on Run 60.
Use --window TRIAL CONFIG to check a continuous sequence from
cloud_line_window.jl, --forecast TRIAL CONFIG for cloud_line_forecast.jl or cloud_line_depth.jl,
or --split TRIAL CONFIG for cloud_line_split.jl.
"""
from collections import defaultdict
import csv
from pathlib import Path
import math
import sys

from cloud_boundary_work import records
from cloud_prefix import STAGES
from cloud_retry_cost import GAMMA, C2, flag
from cloud_line_budget import line_energy


def work(prefix,first,last):
    stages = defaultdict(list)
    for row in records(prefix/"h2_stages.csv"):
        stages[int(row["step"])].append(row)
    expected = first
    for row in records(prefix/"solver.csv"):
        step = int(row["step"])
        if not first<=step<=last:
            continue
        group = stages[step]
        if step!=expected or tuple(r["stage"] for r in group)!=STAGES[row["mode"]]:
            raise ValueError("Incomplete stage history")
        expected += 1
        solves = [int(r["solves"]) for r in group]
        total = sum(solves)
        calls = int(row["h2_transfers"])+int(row["h2_reuses"])
        if min(solves)<1 or calls<total+len(group):
            raise ValueError("Missing H₂ refresh")
        n = int(row["newton"])
        yield dict(step=step,dt_s=row["dt_s"],mode=row["mode"],wall_s=row["wall_s"],
                   newton=n,gmres=row["gmres"],midpoint=solves[0] if len(group)==2 else None,
                   endpoint=solves[-1],gas_solves=total,newton_per_solve=n/total,
                   transfers=row["h2_transfers"],reuses=row["h2_reuses"],
                   extra_calls=calls-total-len(group),
                   relative=max(float(r["relative"]) for r in group),
                   thermal=max(float(r["thermal"]) for r in group))
    if expected!=last+1:
        raise ValueError("Short solver history")


def check_stage(group,limit):
    mixed = False
    for i,r in enumerate(group,1):
        defect = float(r["thermal"])
        ratio = ((float(r["fresh_erg_s"])-float(r["held_erg_s"]))*
                 float(r["dt"])/float(r["mass_cs2"]))
        if (int(r["iteration"])!=i or abs(ratio)!=defect or ratio!=float(r["signed"]) or
                (r["mixed_input"]=="true")!=mixed or
                (r["accept"]=="true")!=(i==len(group)) or
                (max(defect,float(r["relative"]))<=limit and not mixed)!=(i==len(group))):
            raise ValueError("Inconsistent acceptance or signed energy defect")
        if any(r[name] not in ("true","false") for name in ("accept","mixed_input","mixed_next")):
            raise ValueError("Malformed iteration flags")
        mixed = r["mixed_next"]=="true"
        if mixed and (r["trial"]=="false" or i in (1,len(group)) or not float(r["alpha"])):
            raise ValueError("Unexpected predicted field")


def check_projection(row,history,active):
    """Check an actual least-squares proposal against signed shell defects."""
    r=row["vector"]
    n=len(r)
    depth=int(row["depth"])
    if (not n or not all(map(math.isfinite,r)) or max(map(abs,r))!=float(row["thermal"])
            or not 1<=int(row["thermal_zone"])<=n or depth<0
            or abs(r[int(row["thermal_zone"])-1])!=float(row["thermal"])
            or (history and len(history[-1])!=n)
            or depth>min(len(history),2 if active else 1) or (depth and not flag(row,"eligible"))):
        raise ValueError("Invalid depth or thermal vector")
    a,b,projected=(float(row[k]) for k in ("a","b","projected"))
    if (not all(map(math.isfinite,(a,b,projected))) or projected<0
            or (depth==2)!=(b!=0) or (depth==0 and a!=0) or (depth==1 and a==0)):
        raise ValueError("Invalid predictor coefficients")
    columns=[]
    current=r
    for p in history[::-1][:depth]:
        columns.append([x-y for x,y in zip(current,p,strict=True)])
        current=p
    fit=r.copy()
    scale=math.hypot(*r)
    for col,factor in zip(columns,(a,b)):
        scale+=abs(factor)*math.hypot(*col)
        fit=[x+factor*y for x,y in zip(fit,col,strict=True)]
    # Dot products and norms sum over n shells. Allow roundoff for the
    # two QR reflectors, projection and independent reconstruction.
    tol=8*n*sys.float_info.epsilon*scale
    if (not math.isfinite(scale) or abs(math.hypot(*fit)-projected)>tol
            or any(abs(math.fsum(x*y for x,y in zip(col,fit)))>tol*math.hypot(*col) for col in columns)):
        raise ValueError("Inconsistent least-squares projection")
    history.append(r)
    del history[:-2]
    return depth


def forecast_stage(stage,settings,active,*,discarded=False):
    """Reconstruct each choice, including the verification after a prediction."""
    limit=settings["h2_coupling_tol"]
    maximum=settings["newton_max_iter"]
    n=pr=gm=deferred=hits=0
    previous=None
    depth_trial="vector" in stage[0]
    history=[]
    may_predict=last_deferred=False
    for i,r in enumerate(stage,1):
        if ((r["theta"],r["dt"])!=(stage[0]["theta"],stage[0]["dt"])
                or not 0<float(r["dt"])<math.inf or float(r["theta"]) not in (.5,1.)):
            raise ValueError("Changed stage clock")
        predicted=flag(r,"predicted")
        if (predicted and not may_predict) or (depth_trial and may_predict!=predicted):
            raise ValueError("Prediction inconsistent with preceding solve")
        n+=int(r["niters"])
        pr+=predicted
        if (int(r["iteration"])!=i or not 1<=i<=maximum or not 1<=int(r["niters"])<=maximum
                or int(r["newton"])!=n or int(r["predictions"])!=pr or int(r["gmres"])<gm):
            raise ValueError("Inconsistent cumulative solve counts")
        gm=int(r["gmres"])
        defects=[float(r[k]) for k in ("thermal","relative")]
        if (not all(0<=v<math.inf for v in defects) or (not depth_trial and float(r["limit"])!=limit)
                or not 0<=float(r["ratio"])<math.inf or int(r["node"])<1):
            raise ValueError("Invalid line or gas diagnostic")
        d=max(defects)
        accepted=d<=limit and not predicted
        eligible=d>limit and i>1 and i+2<=maximum
        if (flag(r,"accepted")!=accepted or (accepted and i!=len(stage))
                or (not discarded and i==len(stage) and not accepted)
                or flag(r,"eligible")!=eligible):
            raise ValueError("Invalid eligibility or closure")
        if depth_trial:
            may_predict=check_projection(r,history,active)>0
            continue
        estimate=d*(d/previous) if eligible and previous else math.inf
        defer=active and eligible and estimate<=limit
        if float(r["estimate"])!=estimate or flag(r,"defer")!=defer:
            raise ValueError("Invalid forecast")
        hits+=last_deferred and accepted
        deferred+=defer
        last_deferred=defer
        may_predict=eligible and not defer
        previous=d
    return deferred,hits


def depth_rows(folder):
    with (folder/"defects.csv").open() as stream:
        for row,vector in zip(records(folder/"depth.csv"),csv.reader(stream),strict=True):
            yield dict(row,vector=list(map(float,vector)))


def window(folder,limit,*,predict,forecast=None):
    """Locate the final accepted stages after any rejected attempts."""
    groups = defaultdict(list)
    depth_trial=(folder/"depth.csv").exists()
    if depth_trial and (forecast is None or (folder/"iterations.csv").exists()):
        raise ValueError("Expected a separate two-direction trial and solver settings")
    for r in depth_rows(folder) if depth_trial else records(folder/"iterations.csv"):
        stages = groups[int(r["step"])]
        if int(r["iteration"])==1:
            stages.append([])
        if not stages:
            raise ValueError("Missing first iteration")
        stages[-1].append(r)
    for row in records(folder/"sequence.csv"):
        step = int(row["step"])
        dt = float(row["dt_s"])
        mode = row.get("mode","trbdf2")
        active = "true" if predict and row["goal"]=="2" else "false"
        stages = groups.pop(step)
        names = STAGES[mode]
        total = gmres = predictions = solves = 0
        closures=[]
        deferred=hits=0
        for name,stage in zip(names,stages[-len(names):],strict=True):
            theta = 0.5 if name=="midpoint" else 1.
            duration = dt*(GAMMA if theta==0.5 else C2 if mode=="trbdf2" else 1.)
            if forecast is None:
                check_stage(stage,limit)
            else:
                d,h=forecast_stage(stage,forecast,active=="true")
                deferred+=d
                hits+=h
                closures.append(dict(stage[-1],stage=name))
                gmres+=int(stage[-1]["gmres"])
            for r in stage:
                if (float(r["dt"])!=duration or float(r["theta"])!=theta
                        or (forecast is None and r["trial"]!=active)):
                    raise ValueError("Inconsistent step, stage or predictor")
                total += int(r["niters"])
                if forecast is None:
                    gmres += int(r["gmres"])
                predictions += flag(r,"mixed_input" if forecast is None else "predicted")
                solves += 1
        extra_n = int(row["accepted_newton"])-total
        extra_g = int(row["gmres"])-gmres
        extra_calls = int(row["transfers"])+int(row["reuses"])-solves-len(names)
        if min(extra_n,extra_g,extra_calls)<0 or (not extra_calls and (extra_n or extra_g)):
            raise ValueError("Stage counts disagree with controller")
        extra={}
        if forecast is not None:
            skipped=stages[:-len(names)]
            for stage in skipped:
                forecast_stage(stage,forecast,active=="true",discarded=True)
            if (sum(int(stage[-1]["gmres"]) for stage in skipped)>extra_g or
                    sum(1+len(stage) for stage in skipped)>extra_calls):
                raise ValueError("Discarded work exceeds step counters")
            for key in ("held","escaped"):
                if line_energy(mode,dt,closures,key)!=float(row[key+"_erg"]):
                    raise ValueError("Inconsistent line energy")
            extra=dict(peak_final_gas=max(float(r["ratio"]) for r in closures))
            if depth_trial:
                extra.update(depth_two=sum(int(r["depth"])==2 for stage in stages[-len(names):] for r in stage))
            else:
                extra=dict(deferred=deferred,hits=hits,**extra,
                           discarded_deferrals=sum(flag(r,"defer") for stage in skipped for r in stage))
        yield dict(step=step,gas_solves=solves,predictions=predictions,newton=total,
                   gmres=gmres,extra_newton=extra_n,extra_gmres=extra_g,extra_calls=extra_calls,**extra)
    if groups:
        raise ValueError("Unused stages")


def trace(pairs,history,limit):
    by_stage = defaultdict(list)
    for r in records(pairs/"iterations.csv"):
        by_stage[int(r["step"]),r["trial"],float(r["theta"])].append(r)
    seen = set()
    for case in records(pairs/"comparison.csv"):
        k,trial = int(case["step"]),case["trial"]
        if (k,trial) in seen or (trial=="true" and (k,"false") not in seen):
            raise ValueError("Unpaired or duplicate comparison")
        seen.add((k,trial))
        control = history[k]
        keys = (("niters","newton"),("gmres","gmres"),("midpoint","midpoint"),("endpoint","endpoint"))
        if trial=="false" and (case["exact"]!="true" or any(int(case[a])!=int(control[b]) for a,b in keys)):
            raise ValueError("Control changed state or solver counts")
        if (trial not in ("true","false") or case["matched"]!="true" or
                float(case["dt"])!=float(control["dt_s"]) or int(case["rejections"])):
            raise ValueError("Expected an exact control and a matched step without retries")
        newton = gmres = 0
        for stage,theta in (("midpoint",0.5),("endpoint",1.)):
            group = by_stage.pop((k,trial,theta))
            if not group or len(group)!=int(case[stage]):
                raise ValueError("Missing line iteration")
            check_stage(group,limit)
            r = group[-1]
            def total(key):
                return sum(int(r[key]) for r in group)
            n,g = total("niters"),total("gmres")
            newton += n
            gmres += g
            yield dict(step=k,trial=trial,stage=stage,solves=len(group),newton=n,gmres=g,
                       predictions=sum(r["mixed_input"]=="true" for r in group),
                       first_thermal=group[0]["thermal"],final_thermal=r["thermal"],
                       final_relative=r["relative"],final_zone=r["zone"],
                       solve_s=math.fsum(float(a["solve_s"]) for a in group),
                       refresh_s=math.fsum(float(a["transfer_s"]) for a in group))
        if (newton,gmres)!=(int(case["niters"]),int(case["gmres"])):
            raise ValueError("Unassigned iterations")
    if by_stage or any((k,"true") not in seen for k,_ in seen):
        raise ValueError("Incomplete trace")


if __name__=="__main__":
    import tomllib
    from compare_projection_window import save
    if sys.argv[1] in ("--window","--split","--forecast"):
        directory,config = map(Path,sys.argv[2:])
        settings = tomllib.loads(config.read_text())["solver"]
        rows = list(window(directory,settings["h2_coupling_tol"],predict=sys.argv[1]!="--split",
                           forecast=settings if sys.argv[1]=="--forecast" else None))
        writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        sys.exit()
    prefix,first,last,out,*pair = sys.argv[1:]
    out = Path(out)
    history = {r["step"]:r for r in work(Path(prefix),int(first),int(last))}
    if pair:
        pairs,config = map(Path,pair)
        limit = tomllib.loads(config.read_text())["solver"]["h2_coupling_tol"]
        save(out/"trace.csv",trace(pairs,history,limit))
    else:
        out.mkdir()
        save(out/"work.csv",history.values())
