"""Velocity and acceleration of the mass initially inside face one at 279.

Compare full Eulerian cloud restarts on common physical clocks. The
selected mass always lies inside the central cell in this window.
"""
import math
from pathlib import Path
import sys
import tomllib

from check_ion_motion import track
from check_core_lw import CLOUD, PARENT, audit_lw
from compare_ir_trials import compare, refinement_work
from check_mixed_support import verified, inspect
from check_lw_dose import BASE, clock, clock_after, mixed_contract, rows, save, snapshot
from check_scatter_window import digest
from compare_cloud_states import shell_volume

MSUN = 1.98847e33


def reference(root):
    path = root/"boundary.toml"
    assert digest(path)==tomllib.loads((BASE/"contract.toml").read_text())["run"]["boundary.toml"]
    boundary = tomllib.loads(path.read_text())
    _,contract = mixed_contract(200)
    start = snapshot(PARENT/"checkpoint-279",contract).state
    mass = start["rho"][0]*shell_volume(0.,start["r"][1])
    old = snapshot(PARENT/"checkpoint-291",contract)
    faces = [{k:float(v) for k,v in r.items()} for r in rows(CLOUD/"support/faces.csv") if r["step"]=="291"]
    inspect(old.state,boundary,faces)
    return mass,old,faces[0],boundary


def sample(parts,n,elapsed,dt,s,mass,f):
    r,u = track(s,mass)
    R = s["r"][1]
    assert 0<r<R and s["r"][0]==0 and f["radius_cm"]==R and f["u_cm_s"]==s["u"][1]
    # The reconstructed r is proportional to rho^(-1/3) for this
    # fixed mass. Continuity gives d(log r)/dt = F_out/(3 M_cell).
    m = s["rho"][0]*shell_volume(0.,R)
    assert math.isclose(m,s["m"][1],rel_tol=4*math.ulp(1.))
    assert math.isclose(u,f["u_cm_s"]*r/R,rel_tol=4*math.ulp(1.))
    radius_rate = r*f["flow"]/(3*m)
    sample_term = u*f["flow"]/(3*m)
    terms = {name:f[name]*r/R for name in
             ("gravity","pressure","viscosity","radiation","advection","mass_term")}
    accel = (r/R)*f["du_dt"]+sample_term
    assert abs(math.fsum([*terms.values(),sample_term,-accel])) <= 32*math.ulp(sum(map(abs,terms.values())))
    return dict(parts=parts,step=n,elapsed=elapsed,dt=dt,mass_solar=mass/MSUN,radius=r,velocity=u,
                radius_rate=radius_rate,face_u=s["u"][1],face_rate=f["du_dt"],accel=accel,
                sample_term=sample_term,**terms,p1=f["p"],p2=f["p_right"],rho=s["rho"][0],
                T=s["T"][0],h2=s["x_chem_2"][0],w=s["w"][1])


def evaluate(folder,parts,source,*,adaptive=False):
    mass,old,face,boundary = source
    ref = folder/"ref"
    target, = rows(ref/"steps.csv")
    assert target==rows(PARENT/"steps.csv")[-1]
    time = old.time,old.time_lo
    duration = float(target["dt"])
    assert clock_after(time,duration)==clock(target)
    if adaptive or parts==1:
        leg = folder/"original" if adaptive else PARENT
        frames = folder/"profiles/x1" if adaptive else folder/"original/x1"
        refinement = None
        _,contract = mixed_contract(200)
    else:
        leg = folder/f"x{parts}"
        frames = folder/"profiles"/leg.name
        refinement = 291,ref,parts,PARENT
        _,contract = mixed_contract(291,ref,parts,restart=(200,PARENT))
    assert tomllib.loads((frames/"contract.toml").read_text())==contract
    steps = {int(x["step"]):x for x in rows(leg/"steps.csv")}
    records = verified(200,leg,frames,boundary,refinement=refinement)
    series = [sample(parts,291,0.,0.,old.state,mass,face)]
    durations = []
    for i,(summary,faces) in enumerate(records,1):
        n = 291+i
        snap = snapshot(leg/f"checkpoint-{n}",contract)
        dt = float(steps[n]["dt"])
        assert summary["step"]==n and dt>0
        if not adaptive:
            assert dt==duration/parts
        durations.append(dt)
        # Match the solver's compensated additions. A single rounded
        # product i*dt loses low bits for some intermediate outputs.
        time = clock_after(time,dt)
        assert time==clock(steps[n])==(snap.time,snap.time_lo)
        series.append(sample(parts,n,math.fsum(durations),dt,snap.state,mass,faces[0]))
    assert len(series)==parts+1
    if adaptive:
        assert durations[0]==duration and clock(steps[292])==clock(target)
    else:
        assert series[-1]["elapsed"]==duration and time==clock(target)
    return series


def summarize(series,prev):
    last = series[-1]
    spans = list(zip(series,series[1:]))
    crossings = [(a,b) for a,b in spans if a["velocity"]*b["velocity"]<0]
    # Include any exactly sampled zero separately.
    def integral(field):
        return math.fsum(.5*b["dt"]*(a[field]+b[field]) for a,b in spans)
    du = last["velocity"]-series[0]["velocity"]
    dr = last["radius"]-series[0]["radius"]
    delta = {}
    for field in ("velocity","accel","radius","T","rho","h2","w"):
        delta["delta_"+field] = "" if prev is None else max(
            abs(b[field]-a[field]) for a,b in zip(prev,series[::last["parts"]//prev[-1]["parts"]],strict=True))
    timing = dict(lower="",upper="",estimate="")
    if len(crossings)==1:
        a,b = crossings[0]
        timing.update(lower=a["elapsed"],upper=b["elapsed"],
                      estimate=a["elapsed"]+b["dt"]*a["velocity"]/(a["velocity"]-b["velocity"]))
    return dict(parts=last["parts"],dt=last["dt"],crossings=len(crossings),
                zeros=sum(r["velocity"]==0 for r in series),**timing,
                velocity=last["velocity"],face_u=last["face_u"],T=last["T"],rho=last["rho"],
                min_accel=min(r["accel"] for r in series),max_accel=max(r["accel"] for r in series),
                pressure=integral("pressure"),gravity=integral("gravity"),
                impulse=integral("accel"),velocity_change=du,velocity_defect=du-integral("accel"),
                radius_defect=dr-integral("radius_rate"),advection_gap=dr-integral("velocity"),**delta)


def audit(folder,root,out,levels=(1,8,16,32)):
    source = reference(root)
    data,results,prev = [],[],None
    for parts in levels:
        current = evaluate(folder,parts,source)
        results.append(summarize(current,prev))
        data.extend(current)
        prev = current
    out.mkdir()
    save(out/"motion.csv",data)
    save(out/"summary.csv",results)
    audit_lw(folder,out,levels)
    if levels==(1,8,16,32):
        a,b,c = (folder/f"x{p}" for p in levels[1:])
        compare(a,b,2,8,out/"profiles",quarter=c)
        timings = list(refinement_work(a,b,c,1))
        for row,parts in zip(timings,levels[1:],strict=True):
            row["mode"] = f"x{parts}"
        save(out/"timing.csv",timings)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected DATA CLOUD_ROOT NEW_OUT")
    audit(*map(Path,sys.argv[1:]))
