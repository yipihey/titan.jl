"""Attribute a pinned replay's solver work to individual stage attempts.

Use only on two-step pairs successfully completed by cloud_retry_trace.jl.
The first step starts with a cold line cache. The following step has the
same cache history as the continuous calculation. Fail closed on any
unexplained rejection, stage, transfer, work count or closure mismatch.
"""
import argparse
from collections import Counter, deque
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_boundary_work import records
from cloud_prefix import STAGES, history, pinned_provenance

GAMMA = 2 - math.sqrt(2)
C2 = (1-GAMMA)/(2-GAMMA)


def flag(row,key):
    return {"true":True,"false":False}[row[key]]


def stage_groups(folder):
    groups = deque()
    for i,r in enumerate(records(folder/"solves.csv"),1):
        if int(r["iteration"])==1:
            groups.append([])
        if not groups or int(r["solve"])!=i or int(r["iteration"])!=len(groups[-1])+1:
            raise ValueError("Unexpected material solve order")
        groups[-1].append(r)
    return groups


def schedule(ref):
    """Reconstruct simple halvings. The third TR failure can share its dt with BE."""
    retries = int(ref["rejected_newton"])
    mode = ref["mode"]
    if (int(ref["rejected_error"]) or not 0<=retries<=2 or mode not in STAGES
            or (mode=="be_fallback" and retries!=2)):
        raise ValueError("Expected simple Newton halvings or first BE fallback")
    tr = (("midpoint",0.5,GAMMA),("endpoint",1.,C2))
    be = (("be_endpoint",1.,1.),)
    for attempt in range(1,retries+2):
        final = attempt==retries+1
        dt = math.ldexp(float(ref["dt_s"]),retries+1-attempt)
        if mode=="be_fallback" and final:
            # Both solves start from the same old state. The discarded
            # TR attempt did not increment the halving counter again.
            yield attempt,dt,False,tr
            yield attempt,dt,True,be
        else:
            yield attempt,dt,final,be if mode=="be" else tr


def linear_summary(work,cap):
    """A finite correction at the GMRES limit need not miss its target."""
    kinds = Counter(w["kind"] for w in work)
    if kinds.keys()-{"initial","augmented","fallback"}:
        raise ValueError("Unknown GMRES call site")
    at_cap = [w for w in work if int(w["iters"])==cap]
    return dict(initial=kinds["initial"],augmented=kinds["augmented"],
                fallback=kinds["fallback"],reused_band=sum(flag(w,"reuse") for w in work),
                at_cap=len(at_cap),met_at_cap=sum(flag(w,"met") for w in at_cap),
                invalid=sum(not flag(w,"ok") for w in work),
                max_ratio=max((float(w["relres"])/float(w["target"]) for w in work),default=None))


def audit(root,pin,folder,anchor,*,detail=False):
    steps = range(anchor,anchor+2)
    pinned_provenance(root,pin,range(anchor-1,anchor+2))
    settings = tomllib.loads((root/"config.toml").read_text())["solver"]
    _,cost = history(root/"solver.csv",((i,None) for i in range(1,anchor+2)))
    _,lines = history(root/"h2_stages.csv",((i,k) for i,r in enumerate(cost,1)
                                           for k in STAGES[r["mode"]]))
    lines = {(int(r["step"]),r["stage"]):r for r in lines}
    groups = stage_groups(folder)
    linear = deque(records(folder/"linear.csv"))
    closures = deque(records(folder/"closure.csv"))
    transfers = deque(records(folder/"transfer.csv"))
    total = 0
    results = []
    for step in steps:
        ref = cost[step-1]
        rows = []
        for attempt,dt,accepted,stages in schedule(ref):
            for stage,theta,factor in stages:
                group = groups.popleft()
                info = dict(step=step,attempt=attempt,accepted=accepted,dt_s=dt,stage=stage,
                            first=int(group[0]["solve"]),last=int(group[-1]["solve"]))
                work = []
                sweeps = []
                def transfer(solve,iteration):
                    t = transfers.popleft()
                    if ((int(t["step"]),float(t["stage_dt"]),float(t["theta"]),
                         int(t["solve"]),int(t["iteration"]))!=(step,dt*factor,theta,solve,iteration)
                            or (t["transfers"],t["reuses"]) not in (("0","1"),("1","0"))):
                        raise ValueError("Wrong line transfer")
                    sweeps.append(t)
                transfer(info["first"],0)
                predictions = 0
                small = False
                for i,r in enumerate(group,1):
                    solve = int(r["solve"])
                    predicted = "predicted" in r and flag(r,"predicted")
                    if predicted and (settings.get("h2_iteration")!="secant" or i<3
                                      or i>=settings["newton_max_iter"] or small):
                        raise ValueError("Unexpected line prediction")
                    predictions += predicted
                    if (int(r["step"]),float(r["stage_dt"]),float(r["theta"]))!=(step,dt*factor,theta):
                        raise ValueError("Wrong clock or stage")
                    gm = 0
                    while linear and int(linear[0]["solve"])==solve:
                        w = linear.popleft()
                        n = int(w["iters"])
                        gm += n
                        total += n
                        relres,target = float(w["relres"]),float(w["target"])
                        if not (0<target<math.inf and relres>=0 and
                                (not flag(w,"ok") or math.isfinite(relres))):
                            raise ValueError("Invalid linear residual or target")
                        met = flag(w,"ok") and relres<=target
                        if (not 0<=n<=settings["gmres_max_iter"] or int(w["gmres_total"])!=total
                                or met!=flag(w,"met") or int(w["step"])!=step
                                or not 1<=int(w["iteration"])<=int(r["niters"])):
                            raise ValueError("Inconsistent linear solve")
                        work.append(w)
                    if gm!=int(r["gmres"]):
                        raise ValueError("Missing GMRES work")
                    if not flag(r,"converged"):
                        if i!=len(group) or accepted:
                            raise ValueError("Unexpected material failure")
                        break
                    transfer(solve,i)
                    c = closures.popleft()
                    if (int(c["solve"])!=solve or int(c["step"])!=step
                            or float(c["limit"])!=settings["h2_coupling_tol"]):
                        raise ValueError("Unmatched closure test")
                    defects = [float(c[k]) for k in ("relative","thermal")]
                    if not all(0<=x<math.inf for x in defects):
                        raise ValueError("Nonfinite or negative closure defect")
                    defect = max(defects)
                    if i==1:
                        first_thermal = float(c["thermal"])
                    # A small defect on a predicted field forces one more
                    # solve using a fresh, unmixed transfer.
                    small = defect<=float(c["limit"])
                    if (small and not predicted)!=(i==len(group)):
                        raise ValueError("Wrong closure decision")
                success = flag(group[-1],"converged")
                if accepted:
                    end = lines[step,stage.removeprefix("be_")]
                    if (int(end["solves"])!=len(group) or
                            any(float(end[k])!=float(c[k]) for k in ("relative","thermal"))):
                        raise ValueError("Different accepted H2 field")
                rows.append(dict(info,success=success,
                    newton=sum(int(r["niters"]) for r in group),
                    cauchy=sum(int(r["ncauchy"]) for r in group),
                    gmres=sum(int(w["iters"]) for w in work),linear=len(work),
                    missed=sum(not flag(w,"met") for w in work),
                    transfers=sum(int(t["transfers"]) for t in sweeps),
                    reuses=sum(int(t["reuses"]) for t in sweeps),
                    material_s=math.fsum(float(r["elapsed"]) for r in group),
                    transfer_s=math.fsum(float(t["elapsed"]) for t in sweeps)))
                if detail:
                    rows[-1].update(linear_summary(work,settings["gmres_max_iter"]))
                if accepted and "predictions" in end:
                    if predictions!=int(end["predictions"]):
                        raise ValueError("Different number of line predictions")
                    if (any(int(end[key])!=rows[-1][key] for key in ("newton","gmres"))
                            or first_thermal!=float(end["first_thermal"])):
                        raise ValueError("Different accepted stage work or initial thermal defect")
                if not success:
                    break
            if accepted!=success:
                raise ValueError("Retry not explained by a failed material solve")
        if sum(r["newton"] for r in rows if r["accepted"])!=int(ref["newton"]):
            raise ValueError("Different accepted Newton work")
        if sum(r["gmres"] for r in rows)!=int(ref["gmres"]):
            raise ValueError("Different total GMRES work")
        for key in ("transfers","reuses"):
            # Only the first predictor of the pair can have a cold-cache difference.
            delta = sum(r[key] for r in rows)-int(ref["h2_"+key])
            if delta and not (step==anchor and rows[0]["reuses"]==0 and
                              delta==(1 if key=="transfers" else -1)):
                raise ValueError("Different transfer work")
        results.extend(rows)
    if groups or linear or transfers or closures:
        raise ValueError("Unaccounted replay records")
    return results


def failure_rows(folder,stages):
    """Compare the two disjoint contributions to the trial merit with the Armijo target.

    A trial below that target on unmasked rows alone need not give an
    admissible or converged step. Scale factors can change between iterations.
    """
    for s in stages:
        if s["success"]:
            continue
        step,number = s["step"],s["last"]
        def subset(file):
            return [r for r in records(folder/(file+".csv"))
                    if (int(r["step"]),int(r["solve"]))==(step,number)]
        material, = subset("solves")
        linear = subset("linear")
        iterations = subset("iterations")
        trials = subset("trials")
        cauchy = subset("cauchy")
        finite = [r for r in trials if math.isfinite(float(r["after"]))]
        if not finite or not iterations or not linear:
            raise ValueError("No diagnostic for a material failure")
        if {int(r["iteration"]) for r in iterations}!=set(range(1,int(material["niters"])+1)):
            raise ValueError("Missing Newton iteration")
        accepted = [r for r in cauchy if flag(r,"armijo") and float(r["after"])<float(r["before"])]
        peak_row,peak_count = Counter(int(r["row"]) for r in finite).most_common(1)[0]
        def norm_error(r):
            a,b,full = (float(r[k]) for k in ("masked","unmasked","after"))
            if not (0<=a<math.inf and 0<=b<math.inf and full>=0):
                raise ValueError("Invalid split norm")
            return abs(math.hypot(a,b)-full)/full if full else math.hypot(a,b)
        yield dict(step=step,attempt=s["attempt"],stage=s["stage"],solve=number,
                   newton=material["niters"],gmres=material["gmres"],linear=len(linear),
                   missed=sum(not flag(r,"met") for r in linear),
                   trials=len(trials),finite=len(finite),
                   masked_above=sum(float(r["masked"])>float(r["threshold"]) for r in finite),
                   unmasked_below=sum(float(r["unmasked"])<=float(r["threshold"]) for r in finite),
                   split_error=max(map(norm_error,finite)),most_common_gap_row=peak_row,
                   row_count=peak_count,masked_gap=sum(flag(r,"at_mask") for r in finite),
                   cauchy_taken=len(accepted),start_peak=iterations[0]["peak"],
                   last_peak=iterations[-1]["peak"],last_dmax=material["dmax"])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("root","pin","folder"):
        p.add_argument(name,type=Path)
    p.add_argument("anchors",type=int,nargs="+")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--failures",action="store_true",help="Compare trial norms for failed material solves")
    mode.add_argument("--linear",action="store_true",help="Show GMRES targets, band reuse and active set work")
    a = p.parse_args()
    rows = []
    for k in a.anchors:
        folder = a.folder/str(k)
        stages = audit(a.root,a.pin,folder,k,detail=a.linear)
        rows.extend(failure_rows(folder,stages) if a.failures else stages)
    if not rows:
        p.error("No matching attempts")
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
