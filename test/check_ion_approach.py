"""Audit a moving cloud at common times and enclosed masses."""
from itertools import accumulate, groupby
import math
import shutil
import tempfile
from pathlib import Path
import sys
import tomllib

from check_ion_radhydro import case, timeline, band, save, records, shell_volume, TOL, GroupMismatch
from check_ion_reversal import checkpoint, digest
from check_ion_early import geometry, track, rows, schedule, MIXED


def attempts(folder,start,N,end,data):
    rejected={}
    if (folder/"reject.csv").is_file():
        for a in rows(folder/"reject.csv"):
            key=tuple(int(a[x]) for x in ("n","i","N"))
            assert key not in rejected
            rejected[key]=a
    assert {x.name for x in folder.glob("rejected-*")}=={
        f"rejected-{n}-{i}-{p}" for n,i,p in rejected}
    def verify(a):
        assert a["reason"] in ("stalled","limit")
        assert 1<=int(a["row"])<=18 and 1<=int(a["k"])<=100
        failed=folder/f'rejected-{a["n"]}-{a["i"]}-{a["N"]}'
        last=list(records(failed,"newton"))[-1]
        assert all(last[k]==float(a[k]) for k in ("n","i","N","dt","row","k","score"))
    keys=[(n,i,parts) for n in range(start,end)
          for i,parts,_ in schedule(rejected,n,N,data[n+1][1],verify)]
    assert not rejected
    return keys


def lw_cost(folder,*,allowance=0.):
    # A necessary condition for accepting early by changing LW alone.
    # We have no intermediate inventory or local exposure guarantee.
    def key(x):
        return tuple(int(x[j]) for j in ("n","i","N","pass"))
    for label,group in groupby(records(folder,"newton"),key):
        it=list(group)
        # A guarded history must already have passed the separate shell
        # exposure and energy audit in check_ion_radhydro.budget.
        end=it[-1]
        assert end["score"]<=TOL or (end["row"]==14 and end["score"]<=allowance and
                                     max(end["other"],end["force"])<=TOL)
        eligible=[s for s in it[:-1] if TOL<s["score"]<=1.e-6 and
                  s["row"]==14 and max(s["force"],s["other"])<=TOL]
        yield dict(zip(("n","i","N","pass"),label)),dict(
            corrections=len(it)-1,largest=sum(x["row"]==14 for x in it[:-1]),
            possible=len(eligible),remaining=int(it[-1]["iter"]-eligible[0]["iter"]) if eligible else 0)


def measure(folder,start,N,end,data,cfg,halo,rate,boundary,series,*,replay_work=None):
    keys=attempts(folder,start,N,end,data)
    ref=data[292][0]
    target=ref["rho"][0]*shell_volume(0.,ref["r"][1])
    powers=iter(records(folder,"power"))
    previous=None
    profiles={}
    def inspect(s,old,new,mass,field,held):
        nonlocal previous
        n,i,p=s["n"],s["i"],s["N"]
        r,u=geometry(new)
        m=list(accumulate(mass,initial=0.))
        radius,speed=track(dict(m=m,r=r,u=u,rho=[b["rho"] for b in new]),target)
        core=new[0]
        span=data[n+1][1]
        sign=1 if n>=292 else -1
        elapsed=math.fsum([s["dt"]*i]+[sign*data[j][1]
                          for j in range(min(n,292)+1,max(n,292)+1)])
        s.update(seconds=elapsed,core_mass=mass[0],rho=core["rho"],pressure=core["pressure"],
                 h2=core["h2"],mp=core["mp"],hm=core["hm"],target=target,
                 mass_radius=radius,mass_velocity=speed,original_r=None,original_u=None)
        for _ in range(s["passes"]):
            lines=[next(powers) for _ in mass]
        if i!=p:
            return
        j=n+1
        s["original_r"],s["original_u"]=track(data[j][0],target)
        point=folder/f"checkpoint-{j}"
        power=[a["outer"]-a["inner"] for a in lines]
        checkpoint(point,dict(i=j,dt=span),new,field,mass,power)
        meta=tomllib.loads((point/"latest.toml").read_text())
        contract=meta["contract"]
        if previous is None:
            assert contract["boundary"]==digest(boundary)
            assert (contract["start"],contract["parts"])==(start,N)
            def source(j):
                if j>=292:
                    return series
                k=next(k for k in (254,260,264,280,292) if k>=j)
                return MIXED/f"early{k}"/"leg"
            assert contract["inputs"]==[digest(source(k)/f"checkpoint-{k}"/"stream.h5")
                                        for k in range(start,304)]
            previous=contract
        assert contract==previous
        profiles[j]=[dict(T=b["T"],r=b["r"],u=b["u"],h2=b["h2"],mp=b["mp"],
                          pressure=b["pressure"],lw=field[3][k]["E"]) for k,b in enumerate(new)]
    steps,_,used=case(folder,start,N,data,cfg,halo,rate,0.,schedule=keys,inspect=inspect,precise=True,
                      replay_work=replay_work)
    assert next(powers,None) is None and not used
    assert list(profiles)==list(range(start+1,end+1))
    costs=[dict(**key,**values) for key,values in lw_cost(folder)]
    assert sum(s["work"] for s in steps)==sum(a["corrections"] for a in costs)
    return steps,profiles,costs


def compare(start,coarse,fine):
    for j in sorted(coarse.keys() & fine.keys()):
        diff={}
        for key in coarse[j][0]:
            value,k=max((abs(a[key]-b[key])/(b[key] if key in ("r","pressure","lw") else 1.),k)
                        for k,(a,b) in enumerate(zip(coarse[j],fine[j],strict=True),1))
            diff[key]=value
            diff[key+"_k"]=k
        yield dict(start=start,step=j,**diff)


def inputs(series,boundary):
    data,cfg=timeline(series,254)
    halo=tomllib.loads(boundary.read_text())["ext_halo"]
    index,rate=band(cfg["radiation"]["edges_ev"])
    assert index==3
    return data,cfg,halo,rate,boundary,series


def match_resume(folder,resumed,start,end):
    for name in ("faces","forces","gas","groups","iterations","lw","newton","power","reject"):
        def portion(path,full):
            with (path/(name+".csv")).open("rb") as stream:
                yield next(stream)
                for line in stream:
                    if not full or start<=int(line.partition(b",")[0])<end:
                        yield line
        for a,b in zip(portion(folder,True),portion(resumed,False),strict=True):
            assert a==b,name
    for j in range(start+1,end+1):
        for name in ("latest.toml","state.toml"):
            f=Path(f"checkpoint-{j}")/name
            assert digest(folder/f)==digest(resumed/f)
    for trial in folder.glob("rejected-*"):
        if start<=int(trial.name.split("-")[1])<end:
            for f in trial.iterdir():
                assert digest(f)==digest(resumed/trial.name/f.name)


def fine_prefix(folder,start,args):
    """Audit the complete trial to reproduce its failure, then the valid prefix."""
    try:
        measure(folder,start,2,274,*args)
    except GroupMismatch as exc:
        assert exc.args[:5]==(273,2 if start==254 else 1,2,23 if start==254 else 21,6)
        failure=dict(start=start,**dict(zip(("n","i","N","k","group","error"),exc.args,strict=True)))
    else:
        raise AssertionError("Expected a recorded group 6 failure")
    with tempfile.TemporaryDirectory() as work:
        prefix=Path(work)
        assert not (folder/"reject.csv").exists()
        for j in range(start+1,274):
            name=f"checkpoint-{j}"
            shutil.copytree(folder/name,prefix/name)
        for f in folder.glob("*.csv"):
            with f.open("rb") as source,(prefix/f.name).open("xb") as target:
                header=next(source)
                target.write(header)
                for line in source:
                    if header.startswith(b"n,") and int(line.partition(b",")[0])>=273:
                        break
                    target.write(line)
        return measure(prefix,start,2,273,*args),failure


def study(root,series,boundary,out):
    args=inputs(series,boundary)
    history=[]
    costs=[]
    diff=[]
    continued=[]
    failures=[]
    for start in (254,260):
        results=[]
        for parts in (1,2):
            folder=root/f"{start}-{parts}"
            if parts==1:
                s,profiles,c=measure(folder,start,parts,303,*args)
                continued.extend(dict(start=start,parts=parts,**x) for x in s if x["n"]>=273)
            else:
                (s,profiles,c),failure=fine_prefix(folder,start,args)
                failures.append(failure)
            history.extend(dict(start=start,parts=parts,**x) for x in s if x["n"]<273)
            costs.extend(dict(start=start,parts=parts,**x) for x in c)
            results.append(profiles)
        diff.extend(compare(start,*results))
    match_resume(root/"260-1",root/"resume",272,273)
    out.mkdir()
    save(out/"steps.csv",history)
    save(out/"continued.csv",continued)
    save(out/"cost.csv",costs)
    save(out/"comparison.csv",diff)
    save(out/"failure.csv",failures)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected TRIALS SERIES BOUNDARY NEW_OUT")
    study(*map(Path,sys.argv[1:]))
