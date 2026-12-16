"""Follow fixed masses through the Run 69 pressure reversal and verify cold continuation."""
import hashlib
import math
from pathlib import Path
import sys
import tomllib

from check_ion_radhydro import case, timeline, band, save, SPECIES, EPS
from check_ion_transport import records, GROUPS

START=292


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def checkpoint(folder,summary,new,field,mass,held,*,clock=None):
    state=folder/"state.toml"
    identity=tomllib.loads((folder/"latest.toml").read_text())
    expected="moving-ions-1" if clock is None else "moving-ions-clock-1"
    assert identity["format"]==expected and identity["sha256"]==digest(state)
    values=tomllib.loads(state.read_text())
    assert values.get("clock")==clock
    assert (values["step"],values["dt"])==(summary["i"],summary["dt"])
    assert values["line_power"]==held and len(values["mass"])==len(new)
    assert values["r"][0]==values["u"][0]==0. and values["F"][:6]==[0.]*6
    for k,(b,z) in enumerate(zip(new,values["gas"],strict=True)):
        assert z["z"]==[b[q] for q in SPECIES]
        assert all(z[j]==b[j] for j in ("rho","T","pressure","energy"))
        assert all(abs(z["totals"][j]/b[key]-1)<64*EPS for j,key in enumerate(("H","D","He")))
        assert abs(values["mass"][k]/mass[k]-1)<8*EPS
        assert values["ir_lo"][k]==b["ir_lo"]
        assert all(values[key][k+1]==b[key] for key in ("r","u"))
        for g in GROUPS:
            assert values["E"][6*k+g-1]==field[g][k]["E"]
            assert values["F"][6*(k+1)+g-1]==field[g][k]["F"]


def match_segment(reference,other,first,last):
    # Compare raw records including all Newton and line iterations.
    for name in ("faces","forces","gas","groups","iterations","lw","newton","power"):
        def subset(folder):
            with (folder/(name+".csv")).open() as f:
                yield next(f)
                for line in f:
                    if first<=int(line.split(",",2)[1])<=last:
                        yield line
        for x,y in zip(subset(reference),subset(other),strict=True):
            assert x==y,(name,x,y)


def trace(source,N,schedule,data,cfg,halo,rate,*,checkpoints=False,visitor=None):
    elapsed=[]
    turns=[]
    refreshed=iter(records(source,"power"))
    def inspect(s,old,new,mass,field,held):
        dt=s["dt"]
        previous=math.fsum(elapsed)
        elapsed.append(dt)
        now=math.fsum(elapsed)
        left,right=old[0],new[0]
        lo,hi=left["u"],right["u"]
        # Quantify the impulse supplied by using midpoint pressure in
        # the first interval, compared with the endpoint traction.
        a,b=left["r"],right["r"]
        area=(4*math.pi/3)*(a*a+a*b+b*b)
        dual=(mass[0]+mass[1])/2
        old_grad=area*(left["pressure"]-old[1]["pressure"])/dual
        new_grad=area*(right["pressure"]-new[1]["pressure"])/dual
        assert math.isclose((old_grad+new_grad)/2,s["pressure_accel"],rel_tol=128*EPS)
        s.update(seconds=now,initial_u=lo,h2=right["h2"],mp=right["mp"],hm=right["hm"],
                 rho=right["rho"],pressure=right["pressure"],specific_energy=right["energy"],
                 gradient_before=old_grad,gradient_after=new_grad,
                 traction_accel=(right["hi"]-new[1]["lo"])/dual,
                 impulse_difference=dt*(old_grad-new_grad)/2)
        if (lo<0<=hi) or (lo>0>=hi):
            turns.append(dict(direction="in" if lo>0 else "out",lo=previous,hi=now,
                              zero=previous-dt*lo/(hi-lo),before=lo,after=hi))
        for _ in range(s["passes"]):
            lines=[next(refreshed) for _ in mass]
        power=[a["outer"]-a["inner"] for a in lines]
        if checkpoints and (s["i"] in (1,N//2) or s["i"]%N==0 or len(elapsed)==len(schedule)):
            checkpoint(source/f'checkpoint-{s["i"]}',s,new,field,mass,power)
        if visitor:
            visitor(s,old,new,mass,field,held,power)
    summary,profile,used=case(source,START,N,data,cfg,halo,rate,0.,
                              schedule=schedule,inspect=inspect)
    assert next(refreshed,None) is None and not used
    return summary,profile,turns


def compare(tag,reference,test):
    a,p,_=reference
    b,q,_=test
    # Match true elapsed times, including different counts in the
    # first step. Keep all 100 shells at every common clock.
    times={s["seconds"]:i for i,s in enumerate(b)}
    common=[(i,times[r["seconds"]]) for i,r in enumerate(a) if r["seconds"] in times]
    assert len(common)==len(a)
    diffs={}
    for key in ("T","u","h2","r","lw"):
        value,k,t=max((abs(p[i*100+k][key]-q[j*100+k][key])/
                       (q[j*100+k][key] if key in ("r","lw") else 1),k+1,a[i]["seconds"])
                      for i,j in common for k in range(100))
        diffs[key]=value
        diffs[key+"_k"]=k
        diffs[key+"_t"]=t
    return dict(pair=tag,clocks=len(common),end=a[-1]["seconds"],**diffs)


def prefix(result,end):
    a,p,turns=result
    return a[:end],p[:100*end],[t for t in turns if t["hi"]<=a[end-1]["seconds"]]


def uniform(N,count):
    return [(i,N) for i in range(1,count+1)]


def startup(folder,N,m):
    return (folder/"first",folder/"rest"),uniform(N*m,m)+uniform(N,N)[1:]


def inputs(series,boundary):
    data,cfg=timeline(series,292)
    halo=tomllib.loads(boundary.read_text())["ext_halo"]
    index,rate=band(cfg["radiation"]["edges_ev"])
    assert index==3
    return data,cfg,halo,rate


def history(folder,prior,series,boundary,out):
    args=inputs(series,boundary)
    # This trajectory failed the independent inventory check. Verify
    # the recorded failure separately and exclude it from the study.
    def charge(x):
        q=math.fsum((x["ne"],x["nHm"],-x["nH2p"],-x["nHp"],-x["nHep"],-2*x["nHepp"],-x["nDp"]))
        return abs(q)/(x["ne"]+x["nHm"])
    failed=records(folder.parent/"failed"/"first","gas")
    assert [(r["i"],r["k"]) for r in failed if charge(r)>128*EPS]==[(2,24)]
    results={}
    details=[]
    reversals=[]
    differences=[]
    for N in (1,2,4,8,16,32):
        tag=f"n{N}"
        if N<=4:
            source=prior/f"reuse-292-{N}"
        elif N in (8,16):
            source=folder/f"full{N}"
        else:
            source=folder/tag
        count=6*N if N in (8,16) else N
        result=trace(source,N,uniform(N,count),*args,checkpoints=count>N)
        results[tag]=result
        if N>1:
            differences.append(compare(f"{N//2} vs {N}",prefix(results[f"n{N//2}"],N//2),prefix(result,N)))
        if N==8:
            match_segment(prior/"reuse-292-8",source,1,8)
            match_segment(source,folder/"split8",2,8)
            for step in (4,8):
                for f in ("latest.toml","state.toml"):
                    path=Path(f"checkpoint-{step}")/f
                    assert (source/path).read_bytes()==(folder/"split8"/path).read_bytes()
    differences.append(compare("8 vs 16 extended",results["n8"],results["n16"]))
    for N,m in ((8,8),(16,4),(8,16)):
        tag=f"checked{N}x{m}"
        source,schedule=startup(folder/tag,N,m)
        result=trace(source,N,schedule,*args)
        results[tag]=result
        # Match the originally proposed clocks, skipping the extra
        # samples inside the initial coarse interval.
        a,p,t=result
        sampled=(a[m-1:],p[100*(m-1):],t)
        differences.append(compare(f"{N} vs {tag}",prefix(results[f"n{N}"],N),sampled))
        differences.append(compare(f"{tag} vs 32",sampled,results["n32"]))
    for name,(summary,profile,turns) in results.items():
        details.extend(dict(run=name,**s) for s in summary)
        reversals.extend(dict(run=name,**s) for s in turns)
    out.mkdir()
    save(out/"steps.csv",details)
    save(out/"turns.csv",reversals)
    save(out/"comparison.csv",differences)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected TRIALS EARLIER_RUNS SERIES BOUNDARY NEW_OUT")
    history(*map(Path,sys.argv[1:]))
