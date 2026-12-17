"""Compare a thermal IR retry cycle, reconstruction and a stationary null test.

Python 3.11+ and HDF5 utilities. Set PYTHONPATH=test:scripts.
"""
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys

from check_growth_window import trajectory
from check_ir_cliff import resolve
from check_ir_schedule import C, reference
from check_lw_cycle import estimates
from cloud_prefix import file_digest, valid_advance
from cloud_ray_balance import balance, history, ray_grid
from compare_cloud_states import check_enabled, checkpoint_config, compare, read
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def capture(root,rows):
    """Keep the unrounded values on the two sides of the transition face."""
    raw,_,first=read(root/"ck/ck_000000000.h5",precise=True)
    for row in rows:
        n=int(row["step"])
        path=root/"ck"/f"ck_{n:09d}.h5"
        digest=file_digest(path)
        cfg,t,s=read(path,precise=True)
        assert digest==file_digest(path) and cfg==raw and first["r"]==s["r"]
        assert t==stamp(row,"time")
        yield dict(step=n,sha256=digest,F32=s["F_1"][31],E31=s["E_1"][30],E32=s["E_1"][31],
                   T31=s["T"][30],T32=s["T"][31],rho32=s["rho"][31],u32=s["u"][31])


def amplitudes(rows,series):
    """Subtract the line joining equal phases, in physical time, for each cycle."""
    assert [r["step"] for r in series]==[r["step"] for r in rows]
    start=next(cycle(rows))["first"]-int(rows[0]["step"])
    for i in range(start,len(rows)-6,6):
        current=series[i:i+7]
        dt=[float(r["dt_s"]) for r in rows[i+1:i+7]]
        total=math.fsum(dt)
        for key in ("F32","E31","E32","T31","T32","rho32","u32"):
            x=[float(r[key]) for r in current]
            drift=x[-1]-x[0]
            delta=[v-x[0]-drift*math.fsum(dt[:j])/total for j,v in enumerate(x)]
            assert delta[0]==0 and all(map(math.isfinite,delta))
            yield dict(step=current[0]["step"],field=key,dt_s=total,start=x[0],drift=drift,
                       excursion=max(delta)-min(delta),relative=(max(delta)-min(delta))/abs(x[0]),
                       reversals=sum((b-a)*(c-b)<0 for a,b,c in zip(x,x[1:],x[2:])))


def cycle(rows):
    """Locate the regular six-step sequence ending at the last recorded retry."""
    assert all(int(b["step"])==1+int(a["step"]) and
               valid_advance(stamp(a,"time"),stamp(b,"time"),float(b["dt_s"]))
               for a,b in zip(rows,rows[1:]))
    end=int(rows[-1]["step"])
    assert int(rows[-1]["rejected_error"])==1
    begin=end
    for r in reversed(rows):
        index=int(r["step"])
        if (r["mode"]!="trbdf2" or int(r["rejected_newton"]) or
                int(r["rejected_error"])!=int((end-index)%6==0)):
            break
        begin=index
    assert end-begin>=12, "Need two complete six-step repetitions"
    start=begin+(end-begin)%6
    for phase in range(6):
        group=[r for r in rows if start<=int(r["step"])<end and (int(r["step"])-start)%6==phase]
        assert len(group)==(end-start)//6
        dt=[float(r["dt_s"]) for r in group]
        error=[float(r["error_estimate"]) for r in group]
        yield dict(first=int(group[0]["step"]),last=int(group[-1]["step"]),cycles=len(group),
                   phase=phase,retries=sum(int(r["rejected_error"]) for r in group),
                   min_dt=min(dt),max_dt=max(dt),min_error=min(error),max_error=max(error),
                   gmres=sum(int(r["gmres"]) for r in group),
                   transfers=sum(int(r["h2_transfers"]) for r in group))


def stationary(folder,ref,start):
    medium=list(records(folder/"medium.csv"))
    n=len(medium)
    assert [int(m["k"]) for m in medium]==list(range(1,n+1))
    for k,m in enumerate(medium):
        assert float(m["flux"])==start["F_1"][k+1] and float(m["r"])==start["r"][k+1]
        assert 0<=float(m["tie"])<=1 and float(m["chi"])>0
    active=[k for k,m in enumerate(medium) if float(m["tie"])>0]
    expected=[float(m["steady"]) for m in medium]
    # Integrate the independent decimal characteristic solution on
    # cylinder volumes computed directly from the spherical radii.
    coefficients=[{k:Decimal(float(v)) for k,v in m.items()} for m in medium]
    zero=[[Decimal(0)]*(n*(n+1)//2) for _ in range(4)]
    flux=reference(coefficients,zero,Decimal(0),lambda *args:(Decimal(0),Decimal(0)))
    # The Julia lengths and areas are binary64. Use the same global
    # geometric rounding allowance as check_ir_cliff_control.prescribed.
    assert max(abs(m-x[2]) for m,x in zip(expected,flux,strict=True))<=32*sys.float_info.epsilon*max(map(abs,expected))
    scale=max(abs(expected[k]) for k in active)
    times=[float(r["dt_s"]) for r in ref]
    samples=iter(records(folder/"stationary.csv"))
    for method in ("constant","shape"):
        for grid in ("original","uniform"):
            for bins in (1,2,4,8,16):
                for i,dt in enumerate(times,1):
                    rows=[next(samples) for _ in range(n)]
                    assert all((r["method"],r["schedule"],int(r["bins"]),int(r["index"]),int(r["k"]))
                               ==(method,grid,bins,i,j) for j,r in enumerate(rows,1))
                    h=float(rows[0]["interval"])
                    assert all(float(r["interval"])==h and float(r["low"])>=0 for r in rows)
                    if grid=="original":
                        assert h==dt
                    else:
                        assert math.isclose(h,math.fsum(times)/len(times),rel_tol=len(times)*sys.float_info.epsilon)
                    gap=[float(r["flux"])-q for r,q in zip(rows,expected,strict=True)]
                    energy=[float(r["energy"])/float(r["steady"])-1 for r in rows]
                    assert all(map(math.isfinite,gap+energy))
                    peak=max(active,key=lambda k:abs(gap[k]))
                    yield dict(method=method,schedule=grid,bins=bins,index=i,dt_s=h,
                               peak_face=peak+2,peak_over_steady=abs(gap[peak])/scale,
                               F32=gap[30],steady_F32=expected[30],tie32=medium[30]["tie"],
                               E31_relative=energy[30],E32_relative=energy[31],
                               balance=rows[0]["defect"])
    assert next(samples,None) is None


def check(root,out):
    data=root/"input"
    rows=list(records(data/"solver.csv"))
    by_step={int(r["step"]):r for r in rows}
    original=reference_window(root/"window",1042,1048,slice_clock=stamp(by_step[1042],"time"))
    path=lambda n:data/"ck"/f"ck_{n:09d}.h5"
    out.mkdir()
    save(out/"cycle.csv",cycle(rows))
    series=list(records(data/"history.csv"))
    assert int(rows[0]["step"])==700 and int(rows[-1]["step"])==1053
    first=1042-int(rows[0]["step"])
    assert list(capture(data,rows[first:]))==[
        dict(step=int(row["step"]),sha256=row["sha256"],
             **{k:float(v) for k,v in row.items() if k not in ("step","sha256")})
        for row in series[first:]]
    save(out/"amplitudes.csv",amplitudes(rows,series))
    save(out/"stationary.csv",stationary(root/"fixed",original,read(path(1042))[2]))
    work,profiles,curves,fields,errors=[],[],[],[],[]
    raw,r,bath,grid=ray_grid(path(0))
    def snapshot(file,shape=False):
        cfg,clock,s=read(file,precise=True)
        if shape:
            check_enabled(checkpoint_config(raw),checkpoint_config(cfg),"radiation","reconstruct_ir")
        else:
            assert cfg==raw
        assert s["r"]==r
        col=history(file,len(grid))
        return clock,(s,col,balance(bath,grid,col,s["E_1"],s["ir_lo"]))
    ref_time=stamp(by_step[1042],"time")
    def measure(name,steps,initial,*,shape=False,replay=False):
        case=root/name
        if replay:
            errors.extend(estimates(case))
        cost=summary(name,steps)
        del cost["wall_s"]
        work.append(cost)
        time,prev=snapshot(initial,shape and name=="continued")
        for row in steps:
            step=int(row["step"])
            file=case/f"trial-{step}.h5" if replay else path(step)
            t,nxt=snapshot(file,shape)
            assert t==stamp(row,"time") and valid_advance(time,t,float(row["dt_s"]))
            elapsed=math.fsum((*t,-ref_time[0],-ref_time[1]))
            if replay:
                _,mid=snapshot(case/f"mid-{step}.h5",shape)
                winner=next(v for v in reversed(errors) if v["case"]==name and v["step"]==step)
                zones={31,32}
                if winner["winner"]=="E1":
                    zones.add(winner["index"])
                for k in sorted(zones):
                    terms,_=resolve((prev,mid,nxt),k,grid[k-1],checkpoint_config(raw)["solver"]["dterr_rtol"])
                    # Radial vacuum travel from face 32 is a scale comparison.
                    # The peak of curvature need not follow one photon.
                    leading=winner["winner"]=="E1" and k==winner["index"]
                    curves.append(dict(case=name,step=step,elapsed_s=elapsed,leading=leading,
                        radial_inner_s=(r[k-1]-r[31])/float(C),radial_outer_s=(r[k]-r[31])/float(C),
                        **terms))
            a,b=prev[0],nxt[0]
            fields.append(dict(case=name,step=step,elapsed_s=elapsed,
                   dt_s=row["dt_s"],F32=b["F_1"][31],delta_F32=b["F_1"][31]-a["F_1"][31],
                   E31=b["E_1"][30],E32=b["E_1"][31],T32=b["T"][31],
                   T32_change=b["T"][31]-a["T"][31],**nxt[2]))
            prev,time=nxt,t
    boundary=path(1042)
    last=1042
    for i,(start,refs,name) in enumerate(((1042,"window","shape"),(1048,"second","continued"))):
        window=reference_window(root/refs,start,start+6,slice_clock=stamp(by_step[start],"time"))
        assert all(all(row[k]==v for k,v in by_step[int(row["step"])].items())
                   for row in window if int(row["step"]) in by_step)
        measure("original"+str(i+1),window,path(start))
        steps,end=trajectory(data,root/name,last,by_step[start],window,anchor=boundary,reconstruct_ir=i==0)
        measure(name,steps,boundary,shape=True,replay=True)
        assert math.isclose(work[-2]["duration_s"],work[-1]["duration_s"],rel_tol=2*sys.float_info.epsilon)
        profiles.extend(dict(case=name,**row) for row in compare(path(start+6),end,reconstruct_ir=True))
        if i==0:
            shape_end=end
        last,boundary=int(steps[-1]["step"]),end
    steps,end=trajectory(data,root/"constant",1042,by_step[1042],original)
    measure("constant",steps,path(1042),replay=True)
    profiles.extend(dict(case="constant",**row) for row in compare(path(1048),end))
    profiles.extend(dict(case="shape_vs_constant",**row) for row in compare(end,shape_end,reconstruct_ir=True))
    if steps[0]["dt_s"]==original[0]["dt_s"]:
        first=root/"constant"/"trial-1043.h5"
        profiles.extend(dict(case="constant_first",**row) for row in compare(path(1043),first))
    for label,table in (("work",work),("matched",profiles),("curvature",curves),
                        ("fields",fields),("estimates",errors)):
        save(out/(label+".csv"),table)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Run with assertions on")
    if sys.argv[1]=="--capture":
        data=Path(sys.argv[3])/"input"
        save(data/"history.csv",capture(Path(sys.argv[2]),records(data/"solver.csv")))
        sys.exit()
    with localcontext() as ctx:
        ctx.prec=80
        check(*map(Path,sys.argv[1:]))
