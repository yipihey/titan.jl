"""Attribute H₂ work using a checked cloud prefix and paired line replays.

Usage: cloud_line_work.py PREFIX FIRST LAST OUT [PAIRS CONFIG]
The optional PAIRS directory is produced by cloud_line_iteration.jl on Run 60.
Use --window TRIAL CONFIG to check a continuous sequence from
cloud_line_window.jl, or --split TRIAL CONFIG for cloud_line_split.jl.
"""
from collections import defaultdict
from pathlib import Path
import math
import sys

from cloud_boundary_work import records
from cloud_prefix import STAGES
from cloud_retry_cost import GAMMA, C2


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


def window(folder,limit,*,predict):
    """Locate the final accepted stages after any rejected attempts."""
    groups = defaultdict(list)
    for r in records(folder/"iterations.csv"):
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
        for name,stage in zip(names,stages[-len(names):],strict=True):
            theta = 0.5 if name=="midpoint" else 1.
            duration = dt*(GAMMA if theta==0.5 else C2 if mode=="trbdf2" else 1.)
            check_stage(stage,limit)
            for r in stage:
                if float(r["dt"])!=duration or float(r["theta"])!=theta or r["trial"]!=active:
                    raise ValueError("Inconsistent step, stage or predictor")
                total += int(r["niters"])
                gmres += int(r["gmres"])
                predictions += r["mixed_input"]=="true"
                solves += 1
        extra_n = int(row["accepted_newton"])-total
        extra_g = int(row["gmres"])-gmres
        extra_calls = int(row["transfers"])+int(row["reuses"])-solves-len(names)
        if min(extra_n,extra_g,extra_calls)<0 or (not extra_calls and (extra_n or extra_g)):
            raise ValueError("Stage counts disagree with controller")
        yield dict(step=step,gas_solves=solves,predictions=predictions,newton=total,
                   gmres=gmres,extra_newton=extra_n,extra_gmres=extra_g,extra_calls=extra_calls)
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
    if sys.argv[1] in ("--window","--split"):
        import csv
        directory,config = map(Path,sys.argv[2:])
        limit = tomllib.loads(config.read_text())["solver"]["h2_coupling_tol"]
        rows = list(window(directory,limit,predict=sys.argv[1]=="--window"))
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
