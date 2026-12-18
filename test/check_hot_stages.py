"""Independently reconstruct each non-IR stiff energy row and TR guard.

Run after the mixed-trial contract and closure checks. Times are seconds,
energies per volume are in erg/cm^3. A frozen root is the endpoint which
would give zero residual for the recorded coefficients and transport.
"""
from itertools import groupby
from pathlib import Path
import csv
import lzma
import math
import sys

from check_ir_coupled import B, C2, C_LIGHT, GAMMA, rows, save, shell_volume
from check_ir_restart import check_errors, selected
from check_lw_shielding import planck
from check_midpoint_groups import group_budget
from check_stream_closure import native, read_power
from compare_cloud_states import checkpoint_config


def stages(path):
    # Fresh experiments write ordinary CSV. Read saved XZ tables one
    # call at a time, retaining the order of rejected attempts too.
    packed = path.with_suffix(".csv.xz")
    if packed.exists() and path.exists():
        raise ValueError(f"Ambiguous stage records in {path.parent}")
    with (lzma.open(packed,"rt",newline="") if packed.exists() else path.open(newline="")) as stream:
        for call,block in groupby(csv.DictReader(stream),key=lambda r:r["call"]):
            cells=list(block)
            assert len(cells)==500
            for j,r in enumerate(cells):
                assert int(r["shell"])==1+j//5 and int(r["group"])==2+j%5
            yield int(call),cells


def attempts(folder,step):
    full=iter(check_errors(folder,step))
    if (folder/"midpoints.csv").exists():
        for mid in rows(folder/"midpoints.csv"):
            if int(mid["step"])!=step:
                continue
            result=None if mid["retry"]=="true" else next(full)
            if result:
                assert result["attempt"]==int(mid["attempt"]) and result["dt"]==mid["dt_s"]
            yield int(mid["attempt"]),float(mid["dt_s"]),mid,result
        assert next(full,None) is None
    else:
        for r in full:
            yield r["attempt"],float(r["dt"]),None,r


def frozen(r,weight):
    # Keep the same multiplication order as the native positivity check.
    v,m,c,dt,k,e,residual=(float(r[x]) for x in
        ("volume","mass","cs","dt","opacity","energy","residual"))
    assert min(v,m,c,dt)>0 and min(k,e)>=0
    assert 0<=weight<=1
    factor=(1+B) if float(r["theta"])==.5 else 1.
    slope=v/dt+0.5*m*(C_LIGHT*(k*(2*weight)))
    power=residual-slope*e
    scale=m*(c*c)
    fraction=(dt*factor)*residual/scale
    return dict(tau=dt*m*C_LIGHT*k/v,root=-power/slope,at_zero=power,
                row=fraction,inventory=e*v/scale,absorption_time_s=(v/m/C_LIGHT/k if k else None))


def audit(parent,folder,out,report=None):
    # Verify stage order, including attempts rejected before a BDF solve.
    log=iter(stages(folder/"stages.csv"))
    observed=(folder/"weights.csv").exists()
    weights=iter(stages(folder/"weights.csv")) if observed else None
    steps=rows(folder/"steps.csv")
    start=int(steps[0]["step"])-1
    config,_,before=native(parent,start)
    cfg=checkpoint_config(config)
    summary,focus,track=[],[],[]
    midpoints=[]
    calls=trials=0
    for n,s in enumerate(steps,start+1):
        assert int(s["step"])==n
        assert int(selected(folder,"restart",n)["newton_rejections"])==0
        conf,clock,after=native(folder,n)
        assert config==conf and clock==(float(s["time"]),float(s["time_lo"]))
        assert before["r"]==after["r"]
        powers=read_power(folder/f"rows-{n}.h5")
        for a,dt,mid,result in attempts(folder,n):
            accepted=bool(result and result["accepted"])
            trials+=1
            if observed:
                index,w=next(weights)
                assert index==trials
            for label,theta,part in (("tr",.5,GAMMA),("bdf",1.,C2)):
                if label=="bdf" and not result:
                    break
                calls+=1
                index,block=next(log)
                assert index==calls
                if label=="tr":
                    tr=block
                info=dict(step=n,attempt=a,stage=label,dt=dt,accepted=int(accepted))
                durations=dt*part
                peaks=[]
                bands=[]
                for j,r in enumerate(block):
                    assert float(r["theta"])==theta and float(r["dt"])==durations
                    assert all(math.isfinite(float(x)) for x in r.values())
                    k,g=j//5,int(r["group"])
                    v=shell_volume(*before["r"][k:k+2])
                    assert v==float(r["volume"])
                    key=f"E_{g}"
                    e0=before[key][k]
                    e=float(r["energy"])
                    t=float(r["temperature"])
                    if theta==.5:
                        assert float(r["old_energy"])==e0
                    else:
                        x=float(tr[j]["energy"])*v
                        assert float(r["old_energy"])==(x+B*(x-e0*v))/v
                    if accepted:
                        assert float(r["residual"])==powers[label+"/continuum"][6*k+g-1]
                        if theta==1:
                            assert e==after[key][k] and t==after["T"][k]
                    weight=theta
                    if observed and theta==.5:
                        z=w[j]
                        assert float(z["t0"])==before["T"][k] and float(z["t1"])==t
                        assert float(z["tr_dt"])==durations
                        weight=float(z["weight"])
                        if z["thermal"]=="false":
                            assert weight==.5
                        else:
                            assert z["thermal"]=="true"
                    value=frozen(r,weight)
                    bands.append(dict(shell=k+1,group=g,**value))
                    if g==2:
                        cs=float(r["cs"])
                        acoustic=float(r["mass"])*(cs*cs)
                        positive=[]
                    positive.append(max(0.,value["at_zero"]))
                    if g==6:
                        duration=durations*((1+B) if theta==.5 else 1.)
                        peaks.append(group_budget(k+1,duration,acoustic,positive))
                    if k==13 and g==5:
                        # Independent thermal spectrum for the shell and band
                        # identified by the original rejected proposal.
                        edges=cfg["radiation"]["edges_ev"][3:5]
                        assert edges==[24.5873888,54.417765]
                        t0=before["T"][k]
                        initial,thermal=(planck(x,edges) for x in (t0,t))
                        source=planck(theta*t+(1-theta)*t0,edges)
                        assert min(initial,thermal,source)>0
                        if observed and theta==.5 and w[j]["thermal"]=="true":
                            # Compare the interpolated energy, avoiding a
                            # poorly conditioned division by the band change.
                            mismatch=(1-weight)*initial+weight*thermal-source
                            assert abs(mismatch)<256*math.ulp(max(initial,thermal))
                        stage_e=(1-weight)*e0+weight*e
                        focus.append(dict(**info,t0=t0,t1=t,weight=weight,initial=e0,
                            endpoint=e,stage_energy=stage_e,planck=source,endpoint_planck=thermal,
                            stage_ratio=stage_e/source,endpoint_ratio=e/thermal,
                            min_ratio=(1-weight)*e0/source,**value))
                winner=max(peaks,key=lambda x:x["fraction"])
                peak={k:winner[k] for k in ("shell","group","erg","acoustic","fraction")}
                if label=="tr":
                    assert (peak["fraction"]>cfg["solver"]["dterr_rtol"])==(result is None)
                    if mid:
                        assert all(float(mid[x])==v for x,v in peak.items())
                    if report is not None:
                        # The winning shell can change after removing LW.
                        lw=max(p["group_3"] for p in peaks)
                        other=max(p["without_lw"] for p in peaks)
                        limit=cfg["solver"]["dterr_rtol"]
                        assert max(lw,other)<=peak["fraction"]
                        midpoints.append(dict(**info,limit=limit,peak=peak["fraction"],
                            shell=peak["shell"],group=peak["group"],lw=lw,without_lw=other,
                            retry=int(result is None),retry_without_lw=int(other>limit)))
                worst=max(bands,key=lambda x:abs(x["row"]))
                summary.append(dict(**info,**peak,largest_row=worst["row"],
                    row_shell=worst["shell"],row_group=worst["group"]))
        track.append(dict(step=n,time=clock[0],low=clock[1],dt=s["dt"],u=after["u"][1],
                          du=(after["u"][1]-before["u"][1])/float(s["dt"]),
                          rho=after["rho"][0],T=after["T"][0],h2=after["x_chem_2"][0],
                          T14=after["T"][13],h2_14=after["x_chem_2"][13],
                          u14=after["u"][14],E5_14=after["E_5"][13]))
        before=after
    assert next(log,None) is None and (not observed or next(weights,None) is None)
    assert len(focus)==len(summary)==calls
    save(out/"guard.csv",summary)
    save(out/"shell14.csv",focus)
    save(out/"collapse.csv",track)
    if report is not None:
        save(report,midpoints)


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (4,5):
        raise SystemExit("Expected PARENT LEG CHECK_DIR [LW_MIDPOINTS_CSV]")
    audit(*map(Path,sys.argv[1:]))
