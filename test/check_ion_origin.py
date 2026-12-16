"""Audit the original z=19 cloud startup, conditional inventory and LW stopping rule."""
from collections import Counter
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_prefix import clock
from compare_cloud_states import read
from check_ion_clock import Replay,digest,case,initial_inventory,EPS,band,save,verify_history
from check_ion_radhydro import table,material,records,budget
from check_ion_paired import lw_blockers
from check_ion_reversal import checkpoint

PIN=Path("docs/verification/z19-ion-secant/startup/prefix.sha256")

def original(root):
    hashes={p:d for d,p in map(str.split,PIN.read_text().splitlines())}
    name="ck/ck_000000000.h5"
    for f in (name,"config.toml","boundary.toml"):
        assert digest(root/f)==hashes[f]
    _,t,initial=read(root/name,precise=True)
    n,start,dt,low=clock(root/name,precise=True)
    assert t==(0.,0.) and (n,start,low)==(0,0.,0.)
    assert not any(initial["w"]) and dt>0
    cfg=tomllib.loads((root/"config.toml").read_text())
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    group,rate=band(cfg["radiation"]["edges_ev"])
    assert group==3
    return initial,cfg,halo,rate,dt

def conditional(start):
    def inventory(snap,k):
        init=initial_inventory(snap,k)
        row=start[k]
        hm,mp=row["nHm"],row["nH2p"]
        assert min(hm,mp)>0
        h,e=init["nH"],init["ne"]
        assert abs(math.fsum((row["nH"],-h,hm,2*mp)))<=64*EPS*h
        assert abs(math.fsum((row["ne"],-e,hm,-mp)))<=64*EPS*e
        assert math.isclose(material(row)["H"]*row["rho"],init["nH_tot"],rel_tol=64*EPS)
        init.update(nH=row["nH"],ne=row["ne"],nHm=hm,nH2p=mp)
        return init
    return inventory

def compare(rows,left,right,a,b):
    for key in ("T","rho","pressure","u","h2","e","mp","hm","lw","ir"):
        changes=[abs(x[key]-y[key]) for x,y in zip(a,b,strict=True)]
        peak=max(changes)
        scale=max(abs(x[key]) for x in a)
        rows.append(dict(left=left,right=right,key=key,absolute=peak,k=1+changes.index(peak),
                         reference=scale,relative=peak/scale if scale else None))


def check(root,folder,out):
    snap,cfg,halo,rate,dt=original(root)
    first=folder/"first"
    start=table(first/"balanced-1","start")
    assert table(folder/"balance/initial","start")==start
    fluxes=table(folder/"balance","balance")
    assert len(fluxes)==len(snap["rho"])
    for k,(a,b) in enumerate(zip(fluxes,start,strict=True),1):
        assert a["k"]==b["k"]==k
        assert (a["h"],a["e"],a["hm"],a["mp"])==(b["nH"],b["ne"],b["nHm"],b["nH2p"])
        assert 0<=a["err"]<=32*EPS
        assert all(0<=a[j]<=128*EPS for j in ("minus","plus"))
    inv=conditional(start)
    allowance=cfg["solver"]["h2_coupling_tol"]
    assert allowance==1.e-6
    expected=dict(source_contract=digest(PIN),boundary=digest(root/"boundary.toml"),start=0,
        limit=.1,inventory="conditional at fixed proton abundance",
        inputs=[digest(root/"ck/ck_000000000.h5"),digest(root/"config.toml")])
    free=folder/"free"
    steps,_,_,retries,_=verify_history(free,2,snap,cfg,halo,rate,expected,inv)
    assert steps[0]["attempt"]==9 and table(free/"step-1","start")==start
    matched=steps[0]["dt"]
    guarded=folder/"guard"
    gs,_,_,bad,target=verify_history(guarded,None,snap,cfg,halo,rate,
                                    dict(**expected,allowance=allowance),inv)
    assert (gs[-1]["time"],gs[-1]["time_lo"])==(target,0.)
    assert table(guarded/"step-1","start")==start
    # For a physical exposure sum, each timestep contributes its final
    # coupled field exactly once. Earlier line iterations are checked but
    # replace each other at the same physical time.
    limits=[]
    for s in gs:
        used=budget(guarded/f"step-{s['step']}",rate,allowance,len(start))
        for row in used:
            limits.append(dict(step=s["step"],accepted=row["iteration"]==s["passes"],**row))
    rejected=[]
    for name,path,failed in (("strict",free,retries),("guarded",guarded,bad)):
        for r in failed:
            trial=path/f"rejected-{r['step']}-{r['attempt']}"
            last=table(trial,"newton")[-1]
            rejected.append(dict(mode=name,**r,row=int(last["row"]),k=int(last["k"]),score=last["score"],
                                 other=max(last["other"],last["force"]),**lw_blockers(trial)))

    summary,comparisons,peaks=[],[],{}
    def audit(name,run,duration,N,tol=0.,initial=snap,inventory=inv):
        # Compare all profiles at exactly the same end time. Rebuild each
        # outgoing power and carry only the final pass to the next step.
        data={0:(initial,0.),1:(None,duration)}
        replay=Replay(rate)
        powers=records(run,"power")
        def capture(s,old,new,mass,field,held):
            for _ in range(s["passes"]):
                line=[next(powers) for _ in new]
            if isinstance(run,tuple):
                point=run[s["i"]-1]/"checkpoint"
                checkpoint(point,s,new,field,mass,[x["outer"]-x["inner"] for x in line])
                c=tomllib.loads((point/"latest.toml").read_text())["contract"]
                assert all(c[k]==v for k,v in expected.items())
                assert (c["duration"],c["parts"],c["allowance"])==(duration,N,tol)
            if s["i"]==N:
                peaks[name]=[dict(**x,lw=field[3][k]["E"],ir=field[1][k]["E"]) for k,x in enumerate(new)]
        rows,_,used=case(run,0,N,data,cfg,halo,rate,tol,replay_work=replay,inventory=inventory,inspect=capture)
        assert next(powers,None) is None
        work=sum(s["work"] for s in rows)
        assert work==sum(1 for r in records(run,"newton") if r["iter"]>0)
        # Include discarded passes in conservative sums of local effects.
        def bound(key):
            counts=Counter()
            for u in used:
                counts[u["k"]]+=u[key]
            return max(counts.values(),default=0.)
        summary.append(dict(case=name,N=N,duration=duration,work=work,relaxed=len(used),
            exposure_sum=bound("exposure"),thermal_sum=bound("thermal"),estimate_sum=bound("estimate"),
            forward=max(math.fsum(p["forward"] for p in loss) for loss in replay.losses.values()),
            **{k:max(abs(s[k]) for s in rows) for k in ("energy","momentum","group","moment","whole","closure")}))
        print(name,work,len(used),flush=True)
    def difference(a,b):
        compare(comparisons,a,b,peaks[a],peaks[b])

    for N in (1,2,4):
        for mode in ("zero","balanced"):
            name=f"{mode}-{N}"
            assert table(first/name,"start")==table(first/f"{mode}-1","start")
            audit(name,first/name,dt,N,inventory=inv if mode=="balanced" else initial_inventory)
        difference(f"zero-{N}",f"balanced-{N}")

    audit("strict-1",free/"step-1",matched,1)
    weak=folder/"weak"
    for h in range(3,10):
        run=weak/f"half-{h}"
        a,=table(run,"input")
        assert (a["dt"],a["allowance"],a["added"],a["exposure"])==(matched*2**(8-h),allowance,0.,0.)
        assert table(run,"start")==start
        audit("guarded-1" if h==8 else run.name,run,a["dt"],1,allowance)
    pulse=[]
    for mode,tol in (("strict",0.),("guarded",allowance)):
        run=weak/mode
        a,=table(run,"input")
        assert (a["dt"],a["exposure"],a["allowance"])==(dt,.1,tol)
        assert math.isclose(a["added"]*dt*rate,.1,rel_tol=4*EPS)
        trial=dict(snap,E_3=[v+a["added"] for v in snap["E_3"]])
        assert table(run,"start")==start
        name="pulse-"+mode
        audit(name,run,dt,1,tol,trial)
        for k,(before,after) in enumerate(zip(start,peaks[name],strict=True),1):
            prior=material(before)["h2"]
            pulse.append(dict(mode=mode,k=k,initial=prior,final=after["h2"],loss=1-after["h2"]/prior))
    for path in (weak/"strict").glob("*.csv"):
        if path.name!="input.csv":
            assert path.read_bytes()==(weak/"guarded"/path.name).read_bytes()
    difference("strict-1","guarded-1")
    for N in (2,4):
        for mode,tol in (("guarded",allowance),("strict",0.)):
            name=f"{mode}-{N}"
            path=folder/"pairs"/name
            if name=="strict-4":
                failed=path/"failed-1"
                assert table(failed,"start")==start and not list(path.glob("step-*"))
                final=table(failed,"newton")[-1]
                assert final["dt"]==matched/4 and final["row"]==14 and final["score"]>1.e-8
                assert max(final["other"],final["force"])<=1.e-8
                with (failed/"failure.csv").open() as f:
                    failure,=csv.DictReader(f)
                assert failure["reason"]=="stalled"
                assert all(float(failure[key])==final[key] for key in ("n","i","N","dt","row","k","score"))
                break
            runs=tuple(path/f"step-{j}" for j in range(1,N+1))
            assert table(runs[0],"start")==start
            audit(name,runs,matched,N,tol)
            difference(f"{mode}-{N//2}",name)
        if f"strict-{N}" in peaks:
            difference(f"strict-{N}",f"guarded-{N}")
    out.mkdir()
    for name,rows in (("summary",summary),("differences",comparisons),("pulse",pulse),
                      ("strict",steps),("guarded",gs),("limits",limits),("retries",rejected)):
        save(out/f"{name}.csv",rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    check(*map(Path,sys.argv[1:]))
