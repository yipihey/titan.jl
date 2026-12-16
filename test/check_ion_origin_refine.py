"""Audit actual timesteps, integrated LW defects and matching cloud states."""
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys
import tomllib

from check_ion_origin import PIN, compare, conditional, digest, original, save, table, verify_history
from check_ion_paired import Replay, lw_blockers
from check_ion_radhydro import budget, case, C, KB, TOL

SPLIT=42888754297.98951
END=686220068767.8322
SURFACE="5b257e1c1f5477f77e7ed3d3f7912969251fe58c29be7ed9a2c4788bfa475aed"


def schedule(parts):
    for lo,hi in ((0.,SPLIT),(SPLIT,END)):
        for j in range(1,parts+1):
            yield float(((parts-j)*Fraction(lo)+j*Fraction(hi))/parts)


def surface(path,group,old,new,mass,bath,compensated):
    """Check net flux after removing the drift, on the small difference scale."""
    edge=table(path,"forces")[-6]
    b=group["surface"]
    assert edge["k"]==group["k"]==len(new) and edge["g"]==group["g"]==1
    x,y=old[-1],new[-1]
    drift=(x["u"]+y["u"])*.5*edge["dipole"]
    correction=C*b*y["ir_lo"]
    terms=[C*b*(group["E"]-bath),C*(b-.5)*(.5*bath),-drift]
    if compensated:
        terms.append(correction)
    # Allow for rounding the products, their sum and the final drift.
    assert abs(math.fsum(terms+[-group["F"]]))<=8*math.ulp(math.fsum(map(abs,terms)))
    area=4*math.pi/3*(x["r"]**2+x["r"]*y["r"]+y["r"]**2)
    factor=area*group["dt"]/(mass[-1]*y["H"]*KB*x["T"])
    return dict(tail_flux=correction,tail_thermal=correction*factor,
                spacing_thermal=C*b*math.ulp(group["E"])*factor)


def check_controls(runs,snap,start,cfg,halo,rate,initial_dt,allowance,extra):
    controls=runs/"controls"
    summary=[]
    differences=[]
    profiles={}
    def audit(path,name,dt,tol,initial):
        assert table(path,"start")==start
        trace=table(path,"newton")
        last=trace[-1]
        assert last["dt"]==dt
        reason="accepted"
        work=sum(r["iter"]>0 for r in trace)
        if (path/"failure.csv").exists():
            with (path/"failure.csv").open() as f:
                failure,=csv.DictReader(f)
            reason=failure["reason"]
            assert tol==0 and reason in ("limit","stalled")
            assert all(float(failure[k])==last[k] for k in ("n","i","N","dt","row","k","score"))
            assert last["row"]==14 and last["score"]>TOL>=max(last["force"],last["other"])
        else:
            def capture(s,old,new,mass,field,held):
                bath=table(path,"bath")[0]["E"]
                surface(path,field[1][-1],old,new,mass,bath,True)
                profiles[name]=[dict(x,lw=field[3][k]["E"],ir=field[1][k]["E"]) for k,x in enumerate(new)]
            history,_,used=case(path,0,1,{0:(initial,0.),1:(None,dt)},cfg,halo,rate,tol,
                replay_work=Replay(rate),inventory=conditional(start),inspect=capture)
            assert history[0]["work"]==work
            if initial is not snap:
                assert not used
        summary.append(dict(name=name,dt=dt,allowance=tol,result=reason,work=work,
            row=int(last["row"]),k=int(last["k"]),score=last["score"],other=max(last["force"],last["other"])))

    for label in extra:
        n=int(label[2:])
        path=controls/f"strict-{n}"
        a,=table(path,"input")
        assert (a["dt"],a["allowance"],a["added"],a["exposure"])==(SPLIT/n,0.,0.,0.)
        audit(path,path.name,SPLIT/n,0.,snap)
        audit(runs/label/"step-1",label,SPLIT/n,allowance,snap)
        if path.name in profiles:
            compare(differences,path.name,label,profiles[path.name],profiles[label])
    for mode,tol in (("strict",0.),("guarded",allowance)):
        path=controls/mode
        a,=table(path,"input")
        assert (a["dt"],a["exposure"],a["allowance"])==(initial_dt,.1,tol)
        assert math.isclose(a["added"]*initial_dt*rate,.1,rel_tol=4*math.ulp(1.))
        initial=dict(snap,E_3=[v+a["added"] for v in snap["E_3"]])
        audit(path,mode,initial_dt,tol,initial)
    for path in (controls/"strict").glob("*.csv"):
        if path.name!="input.csv":
            assert path.read_bytes()==(controls/"guarded"/path.name).read_bytes()
    compare(differences,"strict","guarded",profiles["strict"],profiles["guarded"])
    return summary,differences


def check(root,runs,out):
    levels=(1,2,4,8)
    extra=("ir2","ir4","ir8")
    snap,cfg,halo,rate,initial_dt=original(root/"initial")
    start=table(root/"first/balanced-1","start")
    inv=conditional(start)
    allowance=cfg["solver"]["h2_coupling_tol"]
    expected=dict(source_contract=digest(PIN),boundary=digest(root/"initial/boundary.toml"),start=0,
        limit=.1,inventory="conditional at fixed proton abundance",allowance=allowance,
        inputs=[digest(root/"initial/ck/ck_000000000.h5"),digest(root/"initial/config.toml")])
    reports=[]
    differences=[]
    retries=[]
    ledgers=[]
    history=[]
    states={}
    for label in (*levels,*extra):
        compensated=label in extra
        parts=int(label[2:]) if compensated else label
        run=runs/label if compensated else root/"guard" if parts==1 else runs/f"n{parts}"
        bath=table(run/"step-1","bath")[0]["E"]
        assert bath==table(root/"guard/step-1","bath")[0]["E"]
        assert table(run/"step-1","start")==start
        contract=tomllib.loads((run/"step-1/checkpoint/latest.toml").read_text())["contract"]
        driver=contract["driver"].copy()
        targets=None
        checks=expected.copy()
        if parts==1:
            assert driver.pop("ion_origin_guarded")==digest(Path("test/ion_origin_guarded.jl"))
            baseline=driver
            identity={k:v for k,v in contract.items() if k!="driver"}
        else:
            assert driver.pop("ion_origin_refine")==digest(Path("test/ion_origin_refine.jl"))
            assert driver==baseline
            reference=identity.copy()
            if compensated:
                reference["solver"]={**identity["solver"],"scripts/ion_transport.jl":SURFACE}
            assert {k:v for k,v in contract.items() if k not in ("driver","refinement")}==reference
            checks["refinement"]=dict(parts=parts,split=SPLIT,target=END)
            targets=list(schedule(parts))
        cells=[[] for _ in start]
        def capture(s,old,new,mass,halo,rows):
            path=run/f"step-{s['step']}"
            groups={(x["k"],x["g"]):x for x in table(path,"groups")}
            if s["time"] in (SPLIT,END) and s["time_lo"]==0:
                states[label,s["time"]]=[dict(x,lw=groups[k,3]["E"],ir=groups[k,1]["E"])
                                         for k,x in enumerate(new,1)]
            s.update(surface(path,groups[len(new),1],old,new,mass,bath,compensated))
            # Count a mass shell once per accepted step. Earlier line
            # passes replace the solution at the same physical time.
            relaxed={x["k"]:x for x in budget(path,rate,allowance,len(new)) if x["iteration"]==s["passes"]}
            final=[x for x in table(path,"lw") if x["pass"]==s["passes"]]
            for k,(x,r,cell) in enumerate(zip(final,rows,cells,strict=True),1):
                assert x["k"]==r["k"]==k and x["E"]==groups[k,3]["E"]
                signed=x["dose"]*x["residual"]
                assert (k in relaxed)==(abs(x["residual"])/x["scale"]>TOL)
                used=relaxed.get(k,{})
                cell.append(dict(relaxed=int(k in relaxed),estimate=used.get("estimate",0.),
                    defect=used.get("exposure",0.),thermal=used.get("thermal",0.),
                    signed_all=signed,absolute_all=abs(signed),unshielded=x["E"]*x["dose"],
                    **{key:r[key] for key in ("exposure","forward","variation","group3")}))
        steps,_,_,failed,target=verify_history(run,None,snap,cfg,halo,rate,checks,inv,capture,targets=targets)
        assert target==END and (steps[-1]["time"],steps[-1]["time_lo"])==(END,0.)
        assert (label,SPLIT) in states
        history.extend(dict(run=label,**s) for s in steps)
        discarded=0
        for r in failed:
            path=run/f"rejected-{r['step']}-{r['attempt']}"
            trace=table(path,"newton")
            work=sum(x["iter"]>0 for x in trace)
            discarded+=work
            last=trace[-1]
            other=max(last["other"],last["force"])
            retries.append(dict(run=label,**r,work=work,row=int(last["row"]),k=int(last["k"]),
                score=last["score"],other=other,only_lw=last["row"]==14 and other<=TOL,
                **lw_blockers(path)))
        sums=[dict(run=label,k=k,**{key:math.fsum(r[key] for r in cell) for key in cell[0]})
              for k,cell in enumerate(cells,1)]
        ledgers.extend(sums)
        def peak(key):
            return max(row[key] for row in sums)
        reports.append(dict(run=label,parts=parts,steps=len(steps),retries=len(failed),
            dt_max=max(s["dt"] for s in steps),dt_effective=math.fsum(s["dt"]**2 for s in steps)/END,
            work=sum(s["work"] for s in steps),discarded=discarded,
            relaxed=sum(int(row["relaxed"]) for row in sums),
            over=sum(row["defect"]>TOL for row in sums),defect=peak("defect"),
            thermal=peak("thermal"),estimate=peak("estimate"),absolute_all=peak("absolute_all"),
            exposure=peak("exposure"),forward=peak("forward"),
            escaped=math.fsum(s["L"]*s["dt"] for s in steps),
            applied=math.fsum(s["applied"]*s["dt"] for s in steps),
            whole=max(abs(s["whole"]) for s in steps)))
        print(label,len(steps),"steps",len(failed),"retries",flush=True)
    for t in (SPLIT,END):
        pairs=[*zip(levels[1:],levels),*zip(extra[1:],extra),*((n,int(n[2:])) for n in extra)]
        for left,right in pairs:
            rows=[]
            compare(rows,left,right,states[left,t],states[right,t])
            differences.extend(dict(time=t,**r) for r in rows)
    matched,errors=check_controls(runs,snap,start,cfg,halo,rate,initial_dt,allowance,extra)
    out.mkdir()
    save(out/"controls.csv",matched)
    save(out/"matched.csv",errors)
    for name,rows in (("summary",reports),("differences",differences),("retries",retries),
                      ("shells",ledgers),("steps",history)):
        save(out/f"{name}.csv",rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected BASE REFINEMENTS NEW_OUT with assertions enabled")
    check(*map(Path,sys.argv[1:]))
