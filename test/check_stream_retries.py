"""Reconstruct the Run 66 time-error retries and count discarded work."""
from itertools import groupby
import math
from pathlib import Path
import sys

from check_cloud_error import estimate
from check_radiation_trace import rows, save
from check_step_growth import growth_caps
from cloud_prefix import clock_after


def clock(row):
    return float(row["time"]), float(row["time_lo"])


def grouped(path, steps):
    records = rows(path)
    groups = [(int(k), list(g)) for k, g in groupby(records, key=lambda r:r["step"])]
    assert [k for k,_ in groups] == steps
    return dict(groups)


def close(a,b):
    # Same controller arithmetic, with possible last-bit libm differences.
    assert math.isclose(a,b,rel_tol=4*sys.float_info.epsilon), (a,b)


def check_trial(ref, path, policy, target):
    steps = rows(path/"steps.csv")
    indices = list(range(74,74+len(steps)))
    assert indices and [int(r["step"]) for r in steps]==indices
    restart = rows(path/"restart.csv")
    stages = grouped(path/"lines.csv",indices)
    errors = grouped(path/"errors.csv",indices)
    limits = grouped(path/"growth.csv",indices) if policy!="fixed" else {}
    original = {int(r["step"]):r for r in rows(ref/"steps.csv")}
    proposals = {int(r["step"]):r for r in rows(ref/"restart.csv")}
    prev = original[73]
    next_dt = float(proposals[73]["dt_next"])
    work, peaks = [], []
    for s,r in zip(steps,restart,strict=True):
        k = int(s["step"])
        assert int(r["step"])==k and int(r["newton_rejections"])==0
        dt,err = float(s["dt"]),float(s["err_est"])
        assert clock_after(clock(prev),dt)==clock(s)>clock(prev)
        lines = stages[k]
        assert [x["stage"] for x in lines]==["midpoint","endpoint"]
        accepted = sum(int(x["gmres"]) for x in lines)
        its = [int(x["newton"]) for x in lines]
        assert sum(its)==int(s["niters"])
        assert max(float(x[j]) for x in lines for j in ("relative","thermal"))==float(s["balance"])<=1e-6
        wasted = int(s["gmres"])-accepted
        n = int(r["error_rejections"])
        assert wasted>=0 and (wasted>0)==(n>0)
        calls = int(r["transfers"])+int(r["reuses"])
        unused = calls-2-sum(int(x["solves"]) for x in lines)
        assert unused>=0 and (unused>0)==(n>0)
        proposed = next_dt
        next_dt = float(r["dt_next"])
        if limits:
            p, = limits[k]
            assert float(p["proposal"])==proposed and int(p["nerror"])==n
            assert int(p["nnewton"])==0 and p["radiation_retry"]=="false"
            assert int(p["it"])==max(its) and (p["low_error"]=="true")== (0<err<.15)
            old,new = growth_caps(max(its),p["cauchy"]=="true",err)
            factor = new if policy=="growth" else min(1.,old) if n else old
            assert old==float(p["original"]) and factor==float(p["factor"])
            if dt<=1.001*float(prev["dt"]):
                factor = min(factor,1.2)
            pi = .9*err**(-.5) if n else .9*err**(-.55)*float(prev["err_est"])**.20
            close(next_dt,dt*max(.5,min(factor,pi)))
            proposed = min(proposed,float(p["cap"]))
        else:
            assert s==original[k] and next_dt==float(proposals[k]["dt_next"])
            assert r["angular"]==proposals[k]["angular"]
        attempts = [(float(duration),list(g)) for duration,g in groupby(errors[k],key=lambda a:a["dt"])]
        assert len(attempts)==n+1
        for i,(duration,terms) in enumerate(attempts):
            close(duration,proposed)
            assert sorted(t["family"] for t in terms)==["E","T","rho","u","w","x","y"]
            winner = max(terms,key=lambda t:float(t["value"]))
            peak = float(winner["value"])
            for t in terms:
                estimate(t)
                assert float(t["rtol"])==.005 and float(t["emax"])==peak
                assert float(t["limit"])==1.2 and (peak<=1.2)==(i==n)
            if i==n:
                assert duration==dt and peak==err
            else:
                proposed = duration*max(.2,min(.7,.8*peak**(-.5)))
            peaks.append(dict(step=k,attempt=i+1,accepted=int(i==n),dt=duration,
                              **{j:winner[j] for j in ("family","component","k","value","before","mid","after")}))
        work.append(dict(step=k,retries=n,newton=sum(its),accepted_gmres=accepted,
                         discarded_gmres=wasted,calls=calls,discarded_calls=unused))
        prev = s
    assert clock(prev)==clock(original[target])
    return work,peaks


def physical_screen(control,peaks,out):
    """Can either physical bound in 5c940226 activate on this interval?"""
    from check_ir_coupled import fields
    results = []
    for k in range(73,1+peaks[-1]["step"]):
        state = fields(control/f"step-{k}.h5")
        r = state["r"]
        columns = [rho*(b-a) for rho,a,b in zip(state["rho"],r[:-1],r[1:],strict=True)]
        assert max(state["T"])<2800 and max(state["rho"])<1e-12 and max(columns)<20
        results.append(dict(step=k,max_K=max(state["T"]),max_g_cm3=max(state["rho"]),
                            max_column_g_cm2=max(columns)))
        for peak in peaks:
            if peak["step"]==k+1 or (peak["step"]==k and peak["accepted"]):
                field = peak["family"]
                assert field in ("T","rho")
                assert state[field][int(peak["k"])-1]==float(peak["before" if peak["step"]>k else "after"])
    save(out/"physical.csv",results)


def main(ref,path,policy,target,out,control=None):
    assert policy in ("fixed","growth","hold")
    work,peaks = check_trial(ref,path,policy,target)
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"peaks.csv",peaks)
    if control:
        assert policy=="fixed"
        physical_screen(control,peaks,out)
    print(policy,len(work),{j:sum(w[j] for w in work) for j in work[0] if j!="step"})


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    _,ref,path,policy,target,out,*control = sys.argv
    main(Path(ref),Path(path),policy,int(target),Path(out),*map(Path,control))
