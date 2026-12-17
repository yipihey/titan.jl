"""Audit a hot-core retry and equal-clock IP replays with independent angular integration."""
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from cloud_prefix import attributes, clock_after
from cloud_ray_balance import balance, history, ray_grid
from compare_cloud_states import compare, read, verify_same_start
from compare_projection_window import records, reference_window, save, summary
from force_window import G
from refinement_cost import stamp


def total(name, steps, radiation, costs=None):
    totals = summary(name,steps)
    assert len(radiation)==len(steps)
    for r,s in zip(radiation,steps,strict=True):
        assert r["step"]==s["step"] and r["dt_s"]==s["dt_s"]
        assert float(r["gross_erg"])/float(r["energy_erg"])==float(r["relative"])
    worst = max(radiation,key=lambda r:float(r["relative"]))
    if costs is not None:
        assert len(costs)==len(steps)
    return dict(**totals,
                newton=sum(int(r.get("accepted_newton",r.get("newton"))) for r in steps),
                peak_error=max(float(r.get("err_est",r.get("error_estimate"))) for r in steps),
                radiation_peak=worst["relative"],zone=worst["shell"],group=worst["group"],
                allocated=sum(int(r["bytes"]) for r in costs) if costs else None,
                compile_s=math.fsum(float(r["compile_s"]) for r in costs) if costs else None)


def estimator(name, trial, steps, anchor):
    trace = list(records(trial/"errors.csv"))
    assert len(trace)==7*len(steps)
    previous = anchor
    for row in steps:
        selected = [r for r in trace if row["step"]==r["step"]]
        assert {r["family"] for r in selected}=={"rho","T","E","x","y","u","w"}
        assert all(float(r["dt"])==float(row["dt_s"]) and
                   float(r["emax"])==float(row["err_est"]) for r in selected)
        winner = max(selected,key=lambda r:float(r["value"]))
        assert winner["value"]==winner["emax"]
        before = read(previous,precise=True)[2]
        previous = trial/f'trial-{row["step"]}.h5'
        after = read(previous,precise=True)[2]
        for term in selected:
            if term["family"] not in ("x","E"):
                continue
            field = ("x_chem_" if term["family"]=="x" else "E_")+term["component"]
            k = int(term["k"])-1
            assert before[field][k]==float(term["before"]) and after[field][k]==float(term["after"])
            offset = float(term["scale"])
            a,b,c = [math.log(float(term[key])+offset) for key in ("before","mid","after")]
            g = 2-math.sqrt(2)
            # The products and reciprocals follow the native estimator.
            value = (float(term["weight"])*((1-g)/3)*
                     abs((c-b)*(1/(1-g))-(b-a)*(1/g))/float(term["rtol"]))
            # Each logarithm can round differently across math libraries.
            eps = max(math.ulp(x) for x in (a,b,c))
            bound = 2*eps*(1/g+1/(1-g))*((1-g)/3)/float(term["rtol"])
            assert abs(value-float(term["value"]))<=bound+4*math.ulp(value)
        yield dict(case=name,**winner)


def verify(root, runs, out):
    meta = json.loads((root/"provenance.json").read_text())
    assert meta["git"]=="5cca66b4375fc5eb9ce5d0da346754240602c9fc" and meta["threads"]=="1"
    assert not (root/"changes.patch").stat().st_size
    ck = root/"ck"
    initial, radii, bath, grid = ray_grid(ck/"ck_000000000.h5")
    first, last = records(root/"solver.csv")
    n = int(first["step"])-1
    anchor = ck/f"ck_{n:09d}.h5"
    cfg, t, base = read(anchor,precise=True)
    assert cfg==initial and base["r"]==radii
    dt = float(attributes(anchor,"/meta/dt_next")[0])
    assert float(first["dt_s"])==float(last["dt_s"])==dt/2
    assert int(first["rejected_newton"])==1
    original = reference_window(root,n,n+2,slice_clock=t)
    stages = list(records(root/"h2_stages.csv"))
    assert len(stages)==2*len(original)
    retained = []
    for r in original:
        pair = [s for s in stages if s["step"]==r["step"]]
        assert [s["stage"] for s in pair]==["midpoint","endpoint"]
        assert sum(int(s["newton"]) for s in pair)==int(r["newton"])
        accepted = sum(int(s["gmres"]) for s in pair)
        outside = int(r["gmres"])-accepted
        assert outside>=0
        retained.append(dict(step=r["step"],gmres=int(r["gmres"]),
                             accepted_stage_gmres=accepted,outside_accepted_stages=outside,
                             rejected_newton=r["rejected_newton"],rejected_error=r["rejected_error"]))
    stop = stamp(last,"time")
    assert clock_after(t,dt)==stop
    work = [total("recorded",original,list(records(root/"radiation_budget.csv")))]
    angles, profiles, peaks, scales = [], [], [], []
    ends = {"recorded":ck/f"ck_{n+2:09d}.h5"}

    def inspect(name, checkpoint, step):
        _,_,state = read(checkpoint,precise=True)
        assert state["r"]==radii
        fields = balance(bath, grid, history(checkpoint,len(grid)), state["E_1"],state["ir_lo"])
        angles.append(dict(case=name,step=step,**fields))
        # Shells sharing the face with the largest measured flux difference
        # at four subdivisions. Counts start from the centre at face zero.
        face=31
        assert state["F_1"][0]==0 and radii[0]==0
        scales.append(dict(case=name,step=step,central_rho=state["rho"][0],central_T=state["T"][0],
                           gas_ff_s=math.sqrt(3*math.pi/(32*G*state["rho"][0])),
                           face=face,r_cm=radii[face],flux=state["F_1"][face],
                           inside_light_s=(radii[face]-radii[face-1])/29979245800,
                           outside_light_s=(radii[face+1]-radii[face])/29979245800,
                           hd38=state["x_chem_6"][37],hd39=state["x_chem_6"][38]))

    def differences(a,b,changed=False):
        for r in compare(ends[a],ends[b],reconstruct_ir=changed):
            profiles.append(dict(reference=a,trial=b,**r))

    inspect("initial",anchor,n)
    for r in original:
        i = int(r["step"])
        file = ck/f"ck_{i:09d}.h5"
        saved,epoch,_ = read(file,precise=True)
        assert saved==cfg and epoch==stamp(r,"time")
        inspect("recorded",file,i)

    for method in ("constant","shape","current","original"):
        traced = method in ("current","original")
        top = runs.parent/method if traced else runs/method
        start = anchor if traced else top/"initial.h5"
        changed = method=="shape"
        if not traced:
            verify_same_start(anchor,start,reconstruct_ir=changed)
        schedules = {"current":(1,), "original":(1,2)}
        for parts in schedules.get(method,(1,2,4)):
            name = f"{method}-{parts}"
            goals = [clock_after(t,dt*(i/parts)) for i in range(1,parts+1)]
            trial = top/str(parts)
            steps, end = trajectory(None,trial,n,dict(time_s=t[0],time_lo_s=t[1]),
                                    [last],anchor=start,targets=goals)
            assert sum(Decimal(float(r["dt_s"])) for r in steps)==Decimal(dt)
            assert float(steps[0]["proposal_s"])==dt
            work.append(total(name,steps,list(records(trial/"radiation.csv")),list(records(trial/"cost.csv"))))
            for row in steps:
                i = int(row["step"])
                inspect(name,trial/f"trial-{i}.h5",i)
            ends[name] = end
            if traced:
                peaks.extend(estimator(name,trial,steps,start))
                if method=="current":
                    subprocess.run(["h5diff","-q",ends["constant-1"],end],check=True)
                    assert list(records(trial/"sequence.csv"))==list(records(runs/"constant/1/sequence.csv"))
                    continue
                differences(name,f"constant-{parts}")
            differences("recorded",name,changed)
            if parts>1:
                differences(f"{method}-{parts//2}",name)
            if changed:
                differences(f"constant-{parts}",name,True)
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"profiles.csv",profiles)
    save(out/"angles.csv",angles)
    save(out/"peaks.csv",peaks)
    save(out/"scales.csv",scales)
    save(out/"stages.csv",retained)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    with localcontext() as ctx:
        ctx.prec=64
        verify(*map(Path,sys.argv[1:]))
