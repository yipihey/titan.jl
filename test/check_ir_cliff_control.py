"""Cross-check duration, solver cost and path errors at Run 96 step 674."""
from decimal import Decimal as D, localcontext
from itertools import groupby
import math
from pathlib import Path
import sys

from check_hd_refinement import clock_after, profiles, stamp, trajectory
from check_ir_paths import average
from check_ir_schedule import C, reference, backtrack
from cloud_prefix import attributes, pinned_provenance
from cloud_ray_balance import history
from compare_cloud_states import read
from compare_projection_window import records, reference_window, save


def controls(root, folder, out):
    prefix = root/"pin"
    pinned_provenance(root,prefix/"prefix.sha256",range(673,692))
    first = root/"ck/ck_000000673.h5"
    _,t,_ = read(first,precise=True)
    proposal = float(attributes(first,"/meta/dt_next")[0])
    target = clock_after(t,proposal)
    ref = reference_window(prefix,673,691,slice_clock=t)
    assert stamp(ref[-2],"time")<target<stamp(ref[-1],"time")
    goal = dict(time_s=target[0],time_lo_s=target[1])
    steps,end = trajectory(root,folder/"landing",690,ref[-2],[goal],targets=[target])
    steps = ref[:-1]+steps
    assert len(steps)==int(steps[-1]["step"])-673
    assert sum(D(float(x["dt_s"])) for x in steps)==D(proposal)
    def work(mode,count,gmres,transfers,radiation):
        return dict(mode=mode,dt_s=proposal,steps=count,gmres=gmres,
                    transfers=transfers,radiation_abs_erg=radiation)
    cost = [work("control",len(steps),sum(int(x["gmres"]) for x in steps),
                 sum(int(x["transfers"]) for x in steps),
                 math.fsum(float(x["absolute_erg"]) for x in steps))]
    differences = []
    for mode in ("recovery","shape","both"):
        path = folder/mode
        row, = records(path/"work.csv")
        dt = float(row["dt"])
        assert float(row["proposal"])==proposal
        file = path/"accepted.h5"
        assert read(file,precise=True)[1]==clock_after(t,dt)
        if dt==proposal:
            differences.extend(profiles(end,file,674,mode))
            rad, = records(path/"radiation.csv")
            assert float(rad["dt_s"])==proposal
            cost.append(work(mode,1,int(row["gmres"]),int(row["transfers"]),float(rad["absolute_erg"])))
    assert any(r["mode"]=="recovery" for r in cost)
    save(out/"matched.csv",differences)
    save(out/"cost.csv",cost)
    energy = [dict(mode="control",absolute_imbalance=math.fsum(abs(float(r["imbalance"])) for r in steps),
                   escaped_erg=math.fsum(float(r["escaped_erg"]) for r in steps))]
    for case in cost[1:]:
        checked, = [r for r in records(folder/"native/checks.csv") if r["name"]==case["mode"]]
        assert all(float(checked[k])==case[k] for k in ("gmres","transfers","radiation_abs_erg"))
        assert float(checked["dt"])==proposal
        assert float(checked["dE_tot"])+float(checked["flux_work"])-float(checked["src_net"])==float(checked["imbalance"])
        energy.append(dict(mode=case["mode"],absolute_imbalance=abs(float(checked["imbalance"])),
                           escaped_erg=float(checked["escaped_erg"])))
    save(out/"energy.csv",energy)


def prescribed(root, folder, out):
    first = root/"ck/ck_000000673.h5"
    _,_,s = read(first,precise=True)
    medium = [{k:D(float(v)) for k,v in row.items()} for row in records(folder/"medium.csv")]
    n = len(medium)
    assert [m["k"] for m in medium]==list(range(1,102))
    assert [float(m["r"]) for m in medium]==s["r"][1:]
    assert [float(m["flux"]) for m in medium]==s["F_1"][1:]
    assert all(m["bath"]==medium[0]["bath"]>0 and m["chi"]>0 and 0<=m["tie"]<=1 for m in medium)
    active = [i for i,m in enumerate(medium) if m["tie"]>0]
    columns = history(first,n)
    dt = float(attributes(root/"ck/ck_000000674.h5","/meta/dt")[0])
    proposal = float(attributes(first,"/meta/dt_next")[0])
    exact = {}
    for t in (dt,proposal):
        for kind,integrate in (("end",backtrack),("mean",average)):
            with localcontext() as ctx:
                ctx.prec=64
                flux = reference(medium,columns,C*D(t),integrate)
                ctx.prec=80
                assert flux==reference(medium,columns,C*D(t),integrate)
            a,b,c = zip(*flux,strict=True)
            exact[t,kind,"constant"],exact[t,kind,"shape"] = a,b
            exact[t,kind,"steady"] = c
            assert max(abs(float(x["steady"])-f) for x,f in zip(medium,c,strict=True))<=32*sys.float_info.epsilon*max(map(abs,c))
    rows = []
    for name,parts in (("steady",[1]),("paths",[1,2,4,8,16])):
        def key(x):
            return x["method"],int(x.get("p",1)),float(x["dt"]),int(x["bins"])
        cases = groupby(records(folder/(name+".csv")),key)
        for method in ("constant","shape"):
            for p in parts:
                for t in (dt,proposal):
                    for bins in (1,8,32):
                        case,stream = next(cases)
                        assert case==(method,p,t,bins)
                        sample = list(stream)
                        assert [int(x["k"]) for x in sample]==list(range(1,n+1))
                        low = min(float(x.get("low","inf")) for x in sample)
                        assert name=="steady" or 0<=low<math.inf
                        info = dict(initial=name,method=method,parts=p,duration_s=t,
                                    bins=bins,min_I=low if name=="paths" else None)
                        for kind,col in (("end","flux"),("mean","mean_flux")):
                            if col not in sample[0]:
                                continue
                            goal = exact[t,kind,"steady" if name=="steady" else method]
                            gap = [float(x[col])-f for x,f in zip(sample,goal,strict=True)]
                            assert all(map(math.isfinite,gap))
                            worst = max(active,key=lambda i:abs(gap[i]))
                            # Use Julia's one-based index, with the origin at face 1.
                            rows.append(dict(**info,kind=kind,worst_face=worst+2,
                                relative=abs(gap[worst])/max(abs(goal[i]) for i in active),
                                delta_face32=gap[30],reference_face32=goal[30]))
        assert next(cases,None) is None
    save(out/"paths.csv",rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise ValueError("Expected ARCHIVE NEW_OUTPUT with assertions")
    folder,out = map(Path,sys.argv[1:])
    with localcontext() as ctx:
        ctx.prec=80
        out.mkdir()
        prescribed(folder/"r96",folder/"fixed",out)
        controls(folder/"r96",folder,out)
