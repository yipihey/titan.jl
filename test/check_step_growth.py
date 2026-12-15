"""Compare 5c940226 growth proposals at archived cloud states.

Use exact stage counts for four traced steps or a clean replay pair. Elsewhere report only
bounds supported by the stage totals. No rule is fed back into a run.
"""
import csv
from pathlib import Path
import math
import sys

base = Path(__file__).resolve().parents[1]/"docs/verification/z19-gravity-time"
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_line_work import work


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def growth_caps(n,cauchy,err):
    """Return the two Newton work caps for a clean TR-BDF2 acceptance."""
    assert n>=1 and err>0
    small=err<.15
    stiff=max(16/max(n,16),1. if err<.50 else .75)
    if cauchy:
        return (1.2 if small or (n<=10 and err<.25) else stiff,
                1.05 if small and n<=8 else .90)
    if n>=16:
        return 1.35 if small else stiff,min(.95,max(.85,15/n))
    if n>=11:
        old=1.35 if small else 1.05
    else:
        old=1.2 if n>=7 and not small else 1.5
    if n>=12:
        return old,1.05 if small else 1.
    if n>=9:
        return old,1.20 if small else 1.10
    return old,1.35 if small and n>=7 else old


def cauchy_flag(trace,stages,dt):
    """Match a clean step to its two replayed stages before using its Cauchy counts."""
    from check_radiation_trace import GAMMA,C2
    assert [r["stage"] for r in stages]==["midpoint","endpoint"]
    for row,original,theta,frac in zip(trace,stages,(.5,1.),(GAMMA,C2),strict=True):
        assert row["reason"]=="ok" and float(row["theta"])==theta
        assert float(row["dt"])==frac*dt and 0<=int(row["ncauchy"])<=int(row["niters"])
        assert int(row["niters"])==int(original["newton"])
        for key in ("relative","thermal"):
            assert float(row[key])==float(original[key])
    return any(int(row["ncauchy"]) for row in trace)


def growth_bounds(folder, *, traces=()):
    """Enclose the possible controller-only factors without inventing stage counts."""
    solver={int(r["step"]):r for r in rows(folder/"solver.csv")}
    replay={}
    unmatched=set(traces)
    for path in unmatched:
        for row in rows(path):
            replay.setdefault(int(row["step"]),[]).append((path,row))
    stages={}
    for row in rows(folder/"h2_stages.csv"):
        if "newton" in row:
            stages.setdefault(int(row["step"]),[]).append(row)
    limits=rows(folder/"limits.csv")
    start,end=(int(limits[i]["step"]) for i in (0,-1))
    for w,l in zip(work(folder,start,end),limits,strict=True):
        k=int(l["step"])
        r=solver[k]
        assert k==w["step"] and float(l["dt_s"])==float(r["dt_s"])
        if (k-1 not in solver or k+1 not in solver or w["mode"]!="trbdf2" or w["extra_calls"] or
            r["next_limiter"]!="controller" or int(r["rejected_error"]) or int(r["rejected_newton"])):
            continue
        prev=solver[k-1]
        if prev["mode"]!="trbdf2":
            continue
        dt,err,prior=float(r["dt_s"]),float(r["error_estimate"]),float(prev["error_estimate"])
        if min(err,prior)<=0:
            continue
        assert dt>0
        observed=float(l["outgoing"])
        request=.9*err**(-.55)*prior**.20
        ceiling=1.2 if dt<=1.001*float(prev["dt_s"]) else 1.5
        def factor(cap):
            return max(.5,min(cap,request,ceiling))
        # Each successful gas solve uses >=1 iteration. Without extra
        # transfers there is no discarded cross-stage retry in the sum.
        candidates=[]
        total=w["newton"]
        if stages:
            mid,end_count=(int(row["newton"]) for row in stages[k])
            assert mid+end_count==total and mid>=w["midpoint"] and end_count>=w["endpoint"]
            splits=(mid,)
        else:
            splits=range(w["midpoint"],total-w["endpoint"]+1)
        flags=(False,True)
        # A saved angular trace for a clean step includes the Cauchy count
        # of each whole stage, even with repeated H₂ field updates.
        if k in replay:
            path,={path for path,_ in replay[k]}
            flags=(cauchy_flag([row for _,row in replay[k]],stages[k],dt),)
            unmatched.discard(path)
        for mid in splits:
            n=max(mid,total-mid)
            for flag in flags:
                old,new=growth_caps(n,flag,err)
                if math.isclose(factor(old),observed,rel_tol=8*sys.float_info.epsilon):
                    candidates.append((n,factor(new)-factor(old)))
        assert candidates,k
        counts,changes=zip(*candidates)
        yield dict(step=k,newton=total,min_peak=min(counts),max_peak=max(counts),
                   outgoing=observed,min_change=min(changes),max_change=max(changes),
                   next_newton_rejections=solver[k+1]["rejected_newton"],
                   next_error_rejections=solver[k+1]["rejected_error"])
    if unmatched:
        raise ValueError(f"No clean decision matched {unmatched}")


def compare_proposals(folder):
    """Compare outgoing limits and incoming retries at the same step.

    limits.csv and the Newton counts refer to the preceding accepted
    state. affine.csv already refers to the next attempted step.
    """
    limits = rows(folder/"limits.csv")
    bounds = {r["step"]:r for r in growth_bounds(folder)}
    incoming = rows(folder/"affine.csv")
    solver = {int(r["step"]):r for r in rows(folder/"solver.csv")}
    for prev,trial in zip(limits[:-1],incoming,strict=True):
        k = int(prev["step"])
        assert int(trial["step"])==k+1
        assert math.isclose(float(prev["dt_s"])*float(prev["outgoing"]),
                            float(trial["proposal_s"]),rel_tol=2*sys.float_info.epsilon)
        s = solver[k+1]
        assert s["rejected_error"]==trial["rejected_error"] and int(s["rejected_newton"])==0
        change = "excluded"
        if k in bounds:
            b = bounds[k]
            lo,hi = b["min_change"],b["max_change"]
            assert lo<=hi
            change = ("shorter" if hi<0 else "longer" if lo>0 else
                      "same" if lo==hi==0 else "uncertain")
        yield dict(step=k+1,newton=change,
                   physical=int(float(prev["capped"])<float(prev["outgoing"])),
                   molecular=int(trial["shorter"]),retried=int(int(s["rejected_error"])>0))


def measure(folder,pair=None):
    solver = {int(r["step"]):r for r in rows(folder/"solver.csv")}
    limits = {int(r["step"]):r for r in rows(folder/"limits.csv")}
    cases=[(139,base/"retries/stages/139"),(150,base/"retries/stages/150"),
           (265,base/"line-work/krylov/265"),(266,base/"line-work/krylov/265")]
    if pair is not None:
        first=int(pair.name)
        cases=[(first,pair),(first+1,pair)]
    for k,d in cases:
        ref,prev = solver[k],solver[k-1]
        trace = [r for r in rows(d/"solves.csv") if int(r["step"])==k]
        assert ref["mode"]=="trbdf2" and ref["next_limiter"]=="controller"
        assert ref["rejected_newton"]==ref["rejected_error"]=="0"
        assert all(r["converged"]=="true" for r in trace)
        mid,end = (sum(int(r["niters"]) for r in trace if float(r["theta"])==theta)
                   for theta in (.5,1.))
        assert mid+end==int(ref["newton"]) and min(mid,end)>0
        iterations = max(mid,end)
        cauchy = sum(int(r["ncauchy"]) for r in trace)
        dt,err = float(ref["dt_s"]),float(ref["error_estimate"])
        prior = float(prev["error_estimate"])
        assert dt>0 and err>0 and prior>0 and (pair is not None or iterations>=16)
        request = .9*err**(-.55)*prior**.20
        ceiling = 1.2 if dt<=1.001*float(prev["dt_s"]) else 1.5
        original,proposed=growth_caps(iterations,cauchy,err)
        observed = float(limits[k]["outgoing"])
        # Allow rounding of the power evaluations and multiplication by dt.
        assert math.isclose(observed,max(.5,min(request,ceiling,original)),
                            rel_tol=8*sys.float_info.epsilon)
        assert limits[k]["capped"]==limits[k]["outgoing"]
        largest=max(int(r["niters"]) for r in trace)
        result=dict(step=k,midpoint=mid,endpoint=end,largest_solve=largest,
                   cauchy=cauchy,error=err,request=request,observed=observed,
                   proposed=max(.5,min(request,ceiling,proposed)),
                   next_newton_rejections=solver[k+1]["rejected_newton"])
        if pair is not None:
            assert sum(int(r["gmres"]) for r in trace)==int(ref["gmres"])
            assert len(trace)+2==int(ref["h2_transfers"])+int(ref["h2_reuses"])
            assert [int(r["iteration"]) for r in trace].count(1)==2
            cap=growth_caps(largest,cauchy,err)[1]
            result.update(using_largest_solve=max(.5,min(request,ceiling,cap)),
                          gas_solves=len(trace),first_newton=sum(int(r["niters"]) for r in trace
                                                                if r["iteration"]=="1"))
        yield result


def exposure(folder):
    """Lower bound on how often growth would be curtailed on the original path."""
    solver = rows(folder/"solver.csv")
    limits = rows(folder/"limits.csv")
    for k,(r,l,w) in enumerate(zip(solver,limits,work(folder,1,len(solver)),strict=True),1):
        assert int(r["step"])==int(l["step"])==w["step"]==k
        # An unrecorded failed endpoint solve would contribute to total
        # Newton work but not the controller's maximum. Exclude extra line
        # calls as well as rejected attempts before using the stage sum.
        if (k==len(solver) or r["mode"]!="trbdf2" or r["next_limiter"]!="controller"
            or w["extra_calls"] or r["rejected_newton"]!="0" or r["rejected_error"]!="0"
            or not 0 < float(r["error_estimate"]) < .15):
            continue
        outgoing = float(l["outgoing"])
        lower = (w["newton"]+1)//2
        # For max stage >=16 the Cauchy branch is capped at 0.90
        # and the remaining branch at most 15/16.
        yield dict(step=k,newton=w["newton"],gas_solves=w["gas_solves"],
                   lower_stage=lower,outgoing=outgoing,
                   certain_cut=int(lower>=16 and outgoing>15/16),
                   next_newton_rejections=solver[k]["rejected_newton"],
                   next_error_rejections=solver[k]["rejected_error"])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    folder=Path(sys.argv[1])
    if len(sys.argv)>=4 and sys.argv[2]=="--resolve":
        records=list(growth_bounds(folder,traces=map(Path,sys.argv[3:])))
    elif len(sys.argv)==4 and sys.argv[2]=="--pair":
        records=list(measure(folder,Path(sys.argv[3])))
    elif sys.argv[2:] in ([],["--exposure"],["--bounds"],["--compare"]):
        method={"--exposure":exposure,"--bounds":growth_bounds,"--compare":compare_proposals}.get(
            sys.argv[2] if len(sys.argv)>2 else None,measure)
        records=list(method(folder))
    else:
        raise ValueError("Expected PREFIX [--exposure|--bounds|--compare|--resolve ANGULAR...|--pair TRACE/ANCHOR]")
    writer = csv.DictWriter(sys.stdout,fieldnames=records[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
