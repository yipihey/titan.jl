"""Compare continued native chemistry trials at each common Run 60 clock."""
from pathlib import Path
from itertools import groupby
import math
import sys

from check_growth_window import trajectory
from check_radiation_trace import rows,save
from cloud_prefix import clock_after,pinned_provenance
from compare_cloud_states import compare,read
from compare_projection_window import reference_window,summary
from refinement_cost import stamp


def verify(run,trial,anchor,prev,original,parts):
    start=int(prev["step"])
    t=stamp(prev,"time")
    targets=[]
    for r in original:
        for _ in range(parts):
            t=clock_after(t,float(r["dt_s"])/parts)
            targets.append(t)
        assert t==stamp(r,"time")
    log,_=trajectory(run,trial,start,prev,original,anchor=anchor,targets=targets)
    endpoints={}
    for r,path,epoch in ion_samples(trial,log):
        i=int(r["goal"])
        if i%parts==0 and epoch==targets[i-1]:
            endpoints[start+i//parts]=path
    assert list(endpoints)==[int(r["step"]) for r in original]
    return log,endpoints


def ion_samples(trial,log):
    for r,h in zip(log,rows(trial/"ions.csv"),strict=True):
        assert r["step"]==h["step"]
        path=trial/f'trial-{r["step"]}.h5'
        _,epoch,state=read(path,precise=True)
        x,y=(state[k] for k in ("x_chem_3","x_chem_4"))
        assert x[0]==float(h["Heplus"]) and y[0]==float(h["Hepp"])
        assert all(min(a,b)>=0 and a+b<=1 for a,b in zip(x,y,strict=True))
        yield r,path,epoch


def intervals(log,parts,start,trial):
    """Expose short landings and the cost of regrowing the next step."""
    for k,group in groupby(log,lambda r:start+1+(int(r["goal"])-1)//parts):
        data=list(group)
        last=data[-1]
        shortest=min(data,key=lambda r:float(r["dt_s"]))
        _,_,state=read(trial/f'trial-{last["step"]}.h5')
        yield dict(reference_step=k,parts=parts,steps=len(data),last=last["step"],
                   min_step=shortest["step"],min_dt_s=shortest["dt_s"],
                   min_proposal_s=shortest["proposal_s"],min_cap_s=shortest["cap_s"],
                   max_dt_s=max(float(r["dt_s"]) for r in data),
                   accepted_newton=sum(int(r["accepted_newton"]) for r in data),
                   T=last["centre_K"],rho=last["centre_rho"],H2=last["centre_xH2"],
                   Heplus=state["x_chem_3"][0],Hepp=state["x_chem_4"][0],
                   **{key:sum(int(r[key]) for r in data)
                      for key in ("gmres","transfers","rejected_newton","rejected_error")})


def temporal_orders(original,history,profiles,finest):
    """Compare adjacent sup norms only while all three grids are nested in time."""
    intervals_by_key={(r["parts"],r["reference_step"]):r for r in history}
    gaps={(r["parts"],r["reference_step"],r["field"]):r for r in profiles}
    for ref in original:
        k=int(ref["step"])
        for n in (finest//4,finest//2,finest):
            interval=intervals_by_key[n,k]
            if (interval["steps"]!=n or interval["rejected_newton"] or interval["rejected_error"]
                    or not float(interval["min_dt_s"])==interval["max_dt_s"]==float(ref["dt_s"])/n):
                # Later states inherit the effect of this irregular interval.
                return
        for field in ("T","rho","x_chem_2","x_chem_3","x_chem_4"):
            a,b=(gaps[n,k,field] for n in (finest//2,finest))
            assert a["time_s"]==b["time_s"]==float(ref["time_s"])
            assert a["entries"]==b["entries"] and a["trial_max_abs"]==b["reference_max_abs"]
            x,y=a["max_abs"],b["max_abs"]
            yield dict(reference_step=k,finest=finest,field=field,coarse_gap=x,fine_gap=y,
                       coarse_shell=a["max_abs_index"],fine_shell=b["max_abs_index"],
                       order=math.log2(x)-math.log2(y) if x and y else None)


def check(root,prefix,native,start,stop,out,trials):
    pinned_provenance(root,prefix/"prefix.sha256",range(start,stop+1))
    anchor=native/f"trial-{start}.h5"
    prev=rows(native/"sequence.csv")[-1]
    assert start==int(prev["step"])
    assert stamp(prev,"time")==stamp(rows(prefix/"solver.csv")[start-1],"time")
    original=reference_window(prefix,start,stop)
    work=[]
    profiles=[]
    history=[]
    previous=None
    for level,path in enumerate(trials):
        parts=2**level
        log,endpoints=verify(root,path,anchor,prev,original,parts)
        history.extend(intervals(log,parts,start,path))
        result=summary(str(parts),log)
        del result["wall_s"]
        work.append(result)
        if previous is not None:
            assert work[0]["duration_s"]==result["duration_s"]
            for k,end in endpoints.items():
                profiles.extend(dict(reference_step=k,parts=parts,**r)
                                for r in compare(previous[k],end))
        previous=endpoints
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"intervals.csv",history)
    if profiles:
        save(out/"profiles.csv",profiles)
    if len(trials)>=3:
        orders=list(temporal_orders(original,history,profiles,parts))
        if orders:
            save(out/"orders.csv",orders)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<8:
        raise RuntimeError("Expected RUN PREFIX NATIVE START STOP OUT FULL [HALF QUARTER ...] with assertions")
    check(*map(Path,sys.argv[1:4]),*map(int,sys.argv[4:6]),Path(sys.argv[6]),list(map(Path,sys.argv[7:])))
