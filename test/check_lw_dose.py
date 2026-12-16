"""Offline sensitivity of molecular survival to errors in LW energy.

Only the direct forward loss is linear in E at fixed material and columns.
Treat hot cells as a numerical extrapolation and list their contribution.
"""
import math
from pathlib import Path
import sys
import tomllib

from check_mixed_lw import band, mixed_contract, response
from check_scatter_window import BASE, clock, clock_after, rows, save, snapshot


def rates(s,c):
    E=s.state["E_3"]
    assert all(math.isfinite(x) and x>=0 for x in E)
    return [x*y for x,y in zip(c,E,strict=True)]


def measure(n,dt,previous,current,samples=None):
    c=response(current,extrapolate=True)
    before,after=rates(previous,response(previous,extrapolate=True)),rates(current,c)
    T,T0=current.state["T"],previous.state["T"]
    E,E0=current.state["E_3"],previous.state["E_3"]
    if samples is not None:
        assert len(samples)==len(E)
        for i,r in enumerate(samples):
            assert (n,i+1,dt,E[i])==(int(r["step"]),int(r["k"]),float(r["dt"]),float(r["E"]))
            assert math.isclose(dt*after[i],float(r["direct"]),rel_tol=32*sys.float_info.epsilon)
    # For linear interpolation in rate, this envelope bounds any path
    # between the shells during this interval. It cannot see an interior peak.
    envelope=[dt*max(a,b) for a,b in zip(before,after,strict=True)]
    k=max(range(len(E)),key=envelope.__getitem__)
    valid=[x for i,x in enumerate(envelope) if max(T[i],T0[i])<=1e4]
    # If E alone is replaced by its previous endpoint value, retain the
    # new shielding. This is a defect estimate, not an integration.
    held=max(dt*coefficient*abs(a-b) for coefficient,a,b in zip(c,E,E0,strict=True))
    assert valid, "No shells in the shielding temperature range"
    return dict(step=n,dt=dt,hot=len(E)-len(valid),zone=k+1,peak=envelope[k],
                in_range=max(valid),held=held,end=max(after)*dt,
                trapezoid=dt*(max(before)+max(after))/2)


def series(folder,native):
    s,contract=mixed_contract(200)
    steps=rows(folder/"steps.csv")
    samples=rows(native/"shells.csv")
    assert len(steps)==92 and len(samples)==100*len(steps)
    for j,r in enumerate(steps):
        n=j+201
        t=snapshot(folder/f"checkpoint-{n}",contract)
        dt=float(r["dt"])
        assert n==int(r["step"]) and dt>0 and t.config==s.config and t.state["r"]==s.state["r"]
        assert clock_after((s.time,s.time_lo),dt)==clock(r)==(t.time,t.time_lo)
        yield measure(n,dt,s,t,samples[j*100:j*100+100])
        s=t


def summarize(parts,steps):
    peak=max(steps,key=lambda r:r["peak"])
    return dict(parts=parts,start=steps[0]["step"]-1,stop=steps[-1]["step"],
                seconds=math.fsum(r["dt"] for r in steps),step=peak["step"],
                peak=peak["peak"],zone=peak["zone"],
                **{k+"_sum":math.fsum(r[k] for r in steps)
                   for k in ("peak","trapezoid","in_range","held","end")})


def refinement(parent,parts):
    turn=parent/"turn"
    ref=turn/"ref"
    fine=turn/f"x{parts}"
    s,contract=mixed_contract(288,ref,parts,restart=(200,parent/"leg"))
    goals=rows(ref/"steps.csv")
    steps=rows(fine/"steps.csv")
    assert len(steps)==parts*len(goals)==4*parts
    for j,r in enumerate(steps):
        n=j+289
        t=snapshot(fine/f"checkpoint-{n}",contract)
        dt=float(r["dt"])
        goal=goals[j//parts]
        assert int(r["step"])==n and dt==float(goal["dt"])/parts and dt>0
        assert s.config==t.config and s.state["r"]==t.state["r"]
        assert clock_after((s.time,s.time_lo),dt)==clock(r)==(t.time,t.time_lo)
        if (j+1)%parts==0:
            assert clock(r)==clock(goal)
        yield measure(n,dt,s,t)
        s=t


def pulse():
    path=BASE/"through180/pulse"
    s=snapshot(BASE/"through170/checkpoint-170",tomllib.loads((BASE/"contract.toml").read_text()))
    dt=float(rows(path/"angular/steps.csv")[0]["dt"])
    injected=[r for r in rows(path/"audit/pulse.csv") if r["mode"]=="angular"]
    comparison=rows(path/"audit/response.csv")
    _,c=band(s.config["radiation"]["edges_ev"])
    for i,(a,b,k) in enumerate(zip(injected,comparison,response(s),strict=True)):
        assert int(a["k"])==i+1==int(b["k"])
        assert float(a["initial"])==s.state["E_3"][i]
        e=float(a["injected"])
        assert e>=0 and math.isclose(dt*c*e,float(a["exposure"]),rel_tol=32*sys.float_info.epsilon)
        yield dict(zone=i+1,dt=dt,initial=dt*k*float(a["initial"]),added=dt*k*e,
                   reduction=1-float(b["pulse"])/float(b["control"]))


def screen(steps,exchange,solver):
    # These are existing tolerances used as comparison scales. Nothing
    # here changes how a Newton correction or time step is accepted.
    chem=solver["h2_coupling_tol"]
    gas=solver["newton_tol"]
    assert 0<chem<1 and 0<gas<1
    changes=[]
    for r,a in zip(steps,exchange,strict=True):
        assert r["step"]==int(a["step"]) and r["dt"]==float(a["dt"])
        heat,push=float(a["thermal"]),float(a["momentum"])
        assert all(0<=x<math.inf for x in (r["held"],heat,push))
        changes.append(r["held"])
        total=math.fsum(changes)
        yield dict(step=r["step"],chemical=r["held"],running=total,thermal=heat,
                   momentum=push,chem_tol=chem,gas_tol=gas,
                   exceeds_scale=int(max(heat,push)>gas or r["held"]>chem),
                   hot=r["hot"])


def audit(folder,native,parent,out):
    data=list(series(folder,native))
    short=data[-4:]
    assert all(clock(a)==clock(b) for a,b in zip(rows(folder/"steps.csv")[-4:],
               rows(parent/"turn/ref/steps.csv"),strict=True))
    summary=[summarize(1,d) for d in (data,data[:60],data[60:],short)]
    for parts in (2,4):
        summary.append(summarize(parts,list(refinement(parent,parts))))
        assert summary[-1]["seconds"]==summary[-2]["seconds"]
    strong=list(pulse())
    solver=mixed_contract(200)[0].config["solver"]
    guards=list(screen(data,rows(native/"exchange.csv"),solver))
    assert max(r["initial"] for r in strong)<solver["h2_coupling_tol"]
    most=max(strong,key=lambda r:abs(r["reduction"]))
    assert most["added"]>solver["h2_coupling_tol"] and most["reduction"]>solver["dterr_rtol"]
    out.mkdir()
    save(out/"screen.csv",guards)
    save(out/"steps.csv",data)
    save(out/"summary.csv",summary)
    save(out/"pulse.csv",strong)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected SERIES NATIVE PARENT NEW_DIRECTORY")
    audit(*map(Path,sys.argv[1:]))
