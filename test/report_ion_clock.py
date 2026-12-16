"""Compare complete moving trajectories at a common time and enclosed masses."""
from collections import Counter, defaultdict
from bisect import bisect_left
from itertools import groupby
import math
from pathlib import Path
import sys

from check_ion_clock import digest, records, save, source_data
from check_ion_paired import lw_limits
from clock_profiles import ZONES
from publish_ion_clock import refresh


def ranking(run,costs,edges):
    """Locate the largest residual before each correction and before the last."""
    counts=Counter()
    final=Counter()
    paths=tuple(run/f"step-{i+1}" for i in sorted({c["n"] for c in costs}))
    passes=groupby(records(paths,"newton"),key=lambda r:(r["n"],r["pass"]))
    for ((n,p),entries),cost in zip(passes,costs,strict=True):
        rows=list(entries)
        assert (n,p,len(rows)-1)==(cost["n"],cost["pass"],cost["corrections"])
        keys=[(int(r["row"]),int(r["k"])) for r in rows[:-1]]
        counts.update(keys)
        if keys:
            final[keys[-1]]+=1
    assert sum(x for (row,_),x in counts.items() if row==14)==sum(c["largest"] for c in costs)
    for row,k in sorted(counts):
        g=row-11 if 12<=row<=17 else None
        yield dict(row=row,k=k,corrections=counts[row,k],last=final[row,k],group=g,
                   low_ev=edges[g-2] if g and g>1 else None,
                   high_ev=edges[g-1] if g and g<=len(edges) else None)


def quantiles(steps,increments):
    """Bracket the 10%, 50% and 90% points without assuming uniform heating."""
    heat=[r["viscosity"] for r in increments]
    assert len(heat)==len(steps) and min(heat)>=0
    total=math.fsum(heat)
    result={}
    for percentile in (10,50,90):
        low=high=None
        if total:
            j=bisect_left(range(len(heat)),total*percentile/100,
                          key=lambda i:math.fsum(heat[:i+1]))
            low=steps[j-1]["time"] if j else 0.
            high=steps[j]["time"]
        result[f"t{percentile}_lo"]=low
        result[f"t{percentile}_hi"]=high
    return result


def integrated(run,steps,rows,zones=ZONES):
    initial=records(run/"step-1","start")
    final=records(run/f"step-{len(steps)}","gas")
    for k,(a,b) in enumerate(zip(initial,final,strict=True),1):
        series=rows[k-1::zones]
        assert k==a["k"]==b["k"] and all(r["k"]==k for r in series)
        names=("stored","compression","viscosity","line",*(f"group{g}" for g in range(1,7)),
               "error","forward","cool","averaged","exposure","variation")
        sums={key:math.fsum(r[key] for r in series) for key in names}
        scale=abs(a["energy"])+abs(b["energy"])+math.fsum(abs(r["stored"]) for r in series)
        assert abs(math.fsum((a["energy"],sums["stored"],-b["energy"])))<=2*math.ulp(scale)
        # The solved transport balance gives a signed net transfer. Summing
        # magnitudes prevents two opposite increments from hiding each other.
        # This measures realized exchange, not the impact of removing the band.
        prior=a
        net=[]
        cool=[]
        for r in series:
            net.append(abs(r["group3"])*prior["rho"]/prior["pressure"])
            if all(10<=cell["T"]<=1.e4 for cell in (prior,r)):
                cool.append(net[-1])
            prior=r
        last=series[-1]
        yield dict(k=k,mass=last["mass"],**sums,**quantiles(steps,series),
                   lw_step_pv=max(net),lw_sum_pv=math.fsum(net),lw_cool_pv=max(cool,default=None),
                   **{key:last[key] for key in ("r","u","rho","T","pressure","h2","mp")})


def compare(coarse,fine):
    assert len(coarse)==len(fine)==ZONES
    for a,b in zip(coarse,fine,strict=True):
        assert (a["mass"],a["k"])==(b["mass"],b["k"])
    for key in ("r","u","rho","T","pressure","h2","mp","stored","compression","viscosity"):
        relative=key in ("r","rho","pressure")
        def distance(a,b):
            return abs(a[key]-b[key])/(b[key] if relative else 1.)
        a,b=max(zip(coarse,fine),key=lambda pair:distance(*pair))
        yield dict(field=key,relative=relative,k=a["k"],mass=a["mass"],
                   difference=distance(a,b),coarse=a[key],fine=b[key])


def study(root,source,boundary,out,view):
    tables=defaultdict(list)
    _,cfg,_,_=source_data(source,boundary,260)
    previous=None
    def record(run,limit,steps,rows,costs,rejected):
        nonlocal previous
        # This study contains no missing or discarded trials. Do not accidentally
        # include a new retry sequence in the cost of accepted corrections.
        assert not rejected
        assert {p.name for p in run.iterdir()}=={f"step-{i+1}" for i in range(len(steps))}
        tables["ranking"].extend(dict(limit=limit,**r) for r in
                                 ranking(run,costs,cfg["radiation"]["edges_ev"]))
        cost={n:list(g) for n,g in groupby(costs,key=lambda c:c["n"])}
        total=0
        for s in steps:
            step=s["step"]
            row,=lw_limits(run/f"step-{step}",cost[step-1])
            assert row["above_target"]==s["work"]
            total+=row["lw_alone"]
            tables["steps"].append(dict(limit=limit,**s,lw_largest=row["lw_largest"],
                                        lw_alone=row["lw_alone"],min_other=row["min_other"]))
        heat=list(integrated(run,steps,rows))
        assert len(heat)==ZONES
        tables["heating"].extend(dict(limit=limit,**r) for r in heat)
        if previous:
            old,coarse=previous
            tables["comparison"].extend(dict(old_limit=old,limit=limit,**r)
                                        for r in compare(coarse,heat))
        previous=(limit,heat)
        tables["summary"].append(dict(limit=limit,count=len(steps),seconds=steps[-1]["time"],
            dt_min=min(s["dt"] for s in steps),dt_max=max(s["dt"] for s in steps),
            work_steps=sum(s["criterion"]=="work" for s in steps),
            pressure_steps=sum(s["criterion"]=="pressure" for s in steps),
            corrections=sum(c["corrections"] for c in costs),
            lw_largest=sum(c["largest"] for c in costs),lw_alone=total,
            velocity=steps[-1]["mass_velocity"],T=steps[-1]["T"],
            **{key:max(r[key] for r in heat if r[key] is not None)
               for key in ("forward","cool","lw_step_pv","lw_sum_pv","lw_cool_pv")},
            **{key:max(abs(s[key]) for s in steps)
               for key in ("whole","whole_relative","inner","inner_relative")},
            **{key:max(s[key] for s in steps) for key in
               ("energy","group","momentum","moment","rebuilt","roundoff","closure","change",
                "change_molecular","exposure_cool","absorption_cool")}))
    refresh(root,source,boundary,view,report=record)
    out.mkdir()
    for name,rows in tables.items():
        save(out/(name+".csv"),rows)
    with (out/"profiles.sha256").open("x") as f:
        for path in sorted(view.iterdir()):
            print(digest(path),path.name,sep="  ",file=f)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected LEVEL_ROOT SOURCE BOUNDARY RESULTS VIEW")
    study(*map(Path,sys.argv[1:]))
