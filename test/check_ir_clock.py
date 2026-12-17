"""Compare transient IR at the same two-word clock with and without reconstruction."""
from decimal import Decimal as D, localcontext
import math
from pathlib import Path
import subprocess
import sys

from check_hd_refinement import clock_after, path, profiles, records, save, stamp, summary, trajectory
from check_ir_schedule import C, reference
from cloud_ray_balance import balance, history, weights
from compare_cloud_states import read


def prescribed(start, end, folder, out):
    """Test recovery of a steady state and independent characteristic integration."""
    cfg, t, s = read(start,precise=True)
    other, u, _ = read(end,precise=True)
    assert cfg==other and t<u
    dt = (D(u[0])-D(t[0])) + (D(u[1])-D(t[1]))
    medium = [{k:D(float(v)) for k,v in r.items()} for r in records(folder/"medium.csv")]
    assert [int(m["k"]) for m in medium]==list(range(1,len(s["r"])))
    assert [float(m["r"]) for m in medium]==s["r"][1:]
    assert [float(m["flux"]) for m in medium]==s["F_1"][1:]
    bath = medium[0]["bath"]
    assert bath>0 and all(m["bath"]==bath and m["chi"]>0 and 0<=m["tie"]<=1 for m in medium)
    columns = history(start,len(medium))
    exact = reference(medium,columns,C*dt)
    with localcontext() as ctx:
        ctx.prec += 16
        assert exact==reference(medium,columns,C*dt)
    fields = list(zip(*exact,strict=True))
    differences = [abs(z-float(m["steady"])) for m,(_,_,z) in zip(medium,exact,strict=True)]
    assert max(differences)<=32*sys.float_info.epsilon*max(map(abs,fields[2]))
    save(out/"reference.csv", (dict(face=k,constant=a,shape=b,steady=c,steady_gap=d)
          for k,((a,b,c),d) in enumerate(zip(exact,differences,strict=True),1)))

    rows = list(records(folder/"sweep.csv"))
    checks = []
    for i,method in enumerate(("constant","shape")):
        for initial in ("checkpoint","steady"):
            goal = fields[2 if initial=="steady" else i]
            for bins in (1,2,4,8,16,32):
                sample = [r for r in rows if r["method"]==method and r["start"]==initial and int(r["bins"])==bins]
                assert [int(r["k"]) for r in sample]==list(range(1,len(medium)+1))
                assert all(D(float(r["dt"]))*bins==dt and float(r["energy"])>0 and
                           float(r["low"])>=0 for r in sample)
                error = [abs(float(r["flux"])-val) for r,val in zip(sample,goal,strict=True)]
                assert all(math.isfinite(e) for e in error)
                k = error.index(max(error))
                active = [j for j,m in enumerate(medium) if m["tie"]>0]
                peak = max(active,key=error.__getitem__)
                checks.append(dict(method=method,start=initial,bins=bins,face=k+1,
                    tie=float(medium[k]["tie"]),flux_error=max(error),relative=max(error)/max(map(abs,goal)),
                    active_face=peak+1,active_relative=error[peak]/max(abs(goal[j]) for j in active)))
    assert len(rows)==len(checks)*len(medium)
    save(out/"fixed.csv",checks)
    return bath


def coupled(source, runs, bath, out):
    anchor, stop = (r for r in records(source/"sequence.csv") if int(r["step"]) in (499,500))
    base, original = path(source,anchor), path(source,stop)
    _, t, s = read(base,precise=True)
    grid = weights(s["r"])
    dt = float(stop["dt_s"])
    work, angles, differences, ends = [], [], [], {}
    for method in ("constant","shape"):
        for parts in (1,2,4,8,"free"):
            name = f"{method}-{parts}"
            folder = runs/method/str(parts)
            if parts=="free":
                last, = records(folder/"sequence.csv")
                targets = [stamp(last,"time")]
                assert float(last["cap_s"])==float(anchor["next_s"])
            else:
                last = stop
                targets = [clock_after(t,dt*(i/parts)) for i in range(1,parts+1)]
            steps,end = trajectory(None,folder,499,anchor,[last],anchor=base,targets=targets)
            if parts!="free":
                # The native controller may further split a requested interval.
                # Roundoff in (i / parts)*dt can make adjacent durations
                # differ by a few ulps. Compare the two clock words exactly.
                assert len(steps)>=parts
                assert sum(D(float(r["dt_s"])) for r in steps)==D(dt)
                ends[method,parts]=end
                if parts>1:
                    differences.extend(profiles(ends[method,parts//2],end,method,f"{parts} vs {parts//2}"))
                if method=="shape":
                    differences.extend(profiles(ends["constant",parts],end,"between",str(parts)))
            elif method=="constant":
                subprocess.run(["h5diff","-q",original,end],check=True)
            work.append(dict(**summary(name,steps),peak_error=max(float(r["err_est"]) for r in steps),
                             peak_dt=max(float(r["dt_s"]) for r in steps)))
            for row in steps:
                checkpoint = path(folder,row)
                _,_,state = read(checkpoint,precise=True)
                values = balance(bath,grid,history(checkpoint,len(grid)),state["E_1"],state["ir_lo"])
                angles.append(dict(case=name,step=row["step"],**values))
    save(out/"angles.csv",angles)
    save(out/"cost.csv",work)
    save(out/"profiles.csv",differences)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Assertions required for replay checks")
    with localcontext() as ctx:
        ctx.prec = 64
        source, hot, runs, out = map(Path,sys.argv[1:])
        out.mkdir()
        for name,a,b in (("hot",hot/"ck/ck_000000410.h5",hot/"ck/ck_000000411.h5"),
                         ("cloud",source/"trial-499.h5",source/"trial-500.h5")):
            (out/name).mkdir()
            bath = prescribed(a,b,runs/name,out/name)
        coupled(source,runs,bath,out)
