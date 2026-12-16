"""Check conserved inventories, signed stage histories and the cost of failed attempts."""
from collections import Counter
import math
from pathlib import Path
import sys

from check_early_hydrogen import check_states
from check_finite_ions import check_conservation, EPS, N, numeric
from check_molecular_inventory import indexed, rows, save

SPECIES=("nH","ne","nH2","nHp","nD","nDp","nHD","nHe","nHep","nHepp","nHm","nH2p")
FLUX=("minus","plus","h2","hp","electron","he1","he2")
GAMMA=2.-math.sqrt(2.)
B=(1.-GAMMA)**2/(GAMMA*(2.-GAMMA))
ROOT=Path(__file__).resolve().parents[1]/"docs/verification/primordial-cell"


def state(r):
    return {k:float(r[k]) for k in SPECIES}


def solved(r,base):
    d=state(r)
    check_conservation(d,base)
    assert 0<=float(r["defect"])<=64*EPS
    for name in FLUX:
        assert 0<=float(r[name])<=128*EPS, (name,r)
    return d


def internal(old,mid,r,base):
    z=state(r)
    for k,x in z.items():
        assert x==mid[k]+(mid[k]-old[k]) and math.isfinite(x)
    # Reconstructing yγ doubles any defect of the rate state and
    # subtracts the starting defect. Reference charge to both inputs.
    h,e,m,p,D,dp,hd,he,i,j,hm,mp=(z[k] for k in SPECIES)
    for terms,ref in (((h,p,2*m,hm,2*mp,hd),base["nH_tot"]),((D,dp,hd),base["nD_tot"]),
                      ((he,i,j),base["nHe_tot"]),((e,hm,-p,-i,-2*j,-dp,-mp),0.)):
        scale=3*ref or 2*(mid["ne"]+mid["nHm"])+old["ne"]+old["nHm"]
        assert abs(math.fsum((*terms,-ref)))<=128*EPS*scale
    return z


def pulse(run):
    assert (run/"initial.csv").read_bytes()==(ROOT/"initial.csv").read_bytes()
    initial=numeric(rows(run/"initial.csv")[0])
    check_conservation(initial,initial)
    stages=iter(rows(run/"stages.csv"))
    states=iter(rows(run/"internal.csv"))
    for mode in ("weak","lw","optical","flash"):
        for n in N:
            old=initial
            for j in range(1,n+1):
                def check(row,phase):
                    assert (row["mode"],int(row["N"]),int(row["step"]))==(mode,n,j)
                    if phase:
                        assert row["phase"]==phase
                        return solved(row,initial)
                    return row
                mid=check(next(stages),"midpoint")
                row=check(next(states),None)
                z=internal(old,mid,row,initial)
                bad=[k for k in SPECIES if z[k]<=0]
                assert bad==(["nHm"] if mode=="optical" and n==1 else [])
                assert row["accepted"]==str(not bad).lower()
                if bad:
                    break
                old=check(next(stages),"endpoint")
            def change(k):
                return "" if bad else old[k]/initial[k]-1
            yield dict(mode=mode,N=n,status="rejected" if bad else "resolved",
                       gamma_Hm=z["nHm"],H2=change("nH2"),Hm=change("nHm"),H2p=change("nH2p"))
    assert next(stages,None) is next(states,None) is None


def assess(folder,original,control=None):
    init=indexed(folder/"initial.csv","step","k")
    stages=indexed(folder/"stages.csv","step","k","phase")
    states=indexed(folder/"internal.csv","step","k")
    failed=indexed(folder/"failures.csv","step","k")
    failfile=folder/"retry-failures.csv"
    fallback=indexed(failfile,"step","k","N") if failfile.exists() else {}
    results={}
    for key,start in original.items():
        failure=failed.pop(key,None)
        reason=failure["reason"] if failure else ""
        phase=failure["phase"] if failure else ""
        result=dict(step=key[0],k=key[1],T=start["T"],reason=reason,phase=phase,
                    row=failure["row"] if failure else "",negative="",signed="",
                    corrections=0,trials=0,iters=0,be1="",be2="",be4="",delta2="",delta4="")
        results[key]=result
        if key not in init:
            assert phase=="setup"
            result["status"]="setup"
            continue
        old=numeric(init.pop(key))
        check_conservation(old,old)
        assert all(old[k]==float(start[k]) for k in ("T","nH_tot","nH2","nHp","nHep","nHepp","nHD","nDp"))
        def get(stage):
            r=stages.pop((*key,stage))
            if stage in ("midpoint","endpoint"):
                result["corrections"]+=int(r["corrections"])
                result["trials"]+=int(r["trials"])
                result["iters"]+=int(r["iter"])
            return solved(r,old)
        if phase=="midpoint":
            result["status"]="midpoint"
        else:
            mid=get("midpoint")
            row=states.pop(key)
            z=internal(old,mid,row,old)
            negative=[k for k in SPECIES if z[k]<=0]
            if negative:
                assert failure is None
                result.update(status="nonpositive",negative="/".join(negative))
            else:
                history={k:z[k]+B*(z[k]-old[k]) for k in SPECIES}
                result["signed"]="/".join(k for k in SPECIES if history[k]<0)
                if phase=="endpoint":
                    result["status"]="endpoint"
                else:
                    assert failure is None
                    result["status"]="resolved"
                    result["final"]=get("endpoint")
            assert row["accepted"]==str(result["status"]=="resolved").lower()
        if control is None or result["status"]=="resolved":
            continue
        previous=None
        for n in (1,2,4):
            stop=fallback.pop((*key,str(n)),None)
            done=int(stop["i"])-1 if stop else n
            assert 0<=done<=n
            for i in range(1,done+1):
                final=get(f"be{n}_{i}")
            result[f"be{n}"]=stop["reason"] if stop else "resolved"
            if previous and not stop:
                # Maximum fractional change in H, H₂, H⁺, both molecular
                # ions and HD, referred to the hydrogen nuclei inventory.
                result[f"delta{n}"]=max(w*abs(final[k]-previous[k]) for k,w in
                    (("nH",1),("nH2",2),("nHp",1),("nHm",1),("nH2p",2),("nHD",1)))/old["nH_tot"]
            previous=None if stop else final
    assert not any((init,states,stages,failed,fallback))
    return results


def audit_seeds(runs):
    candidate=runs/"candidate"
    initial=indexed(candidate/"initial.csv","step","k")
    failed=indexed(candidate/"retry-failures.csv","step","k","N")
    for mode in ("seed","chain"):
        data=indexed(runs/mode/"summary.csv","step","k","N")
        states=indexed(runs/mode/"stages.csv","step","k","N","phase")
        assert data.keys()==failed.keys()
        for key,r in data.items():
            a=numeric(initial[key[:2]])
            j=float(r["start"])
            assert j==a["nHepp"] and failed[key]["i"]=="1"
            if mode=="seed":
                dt=float(r["dt"])
                assert float(r["seed"])==(j/dt+float(r["production"]))/(1/dt+float(r["loss"])/j)
            assert 0<float(r["seed"])<math.inf
            done=int(r["done"])
            assert 0<=done<=int(key[2]) and (r["reason"]=="")==(done==int(key[2]))
            for i in range(1,done+1):
                solved(states.pop((*key,str(i))),a)
            yield dict(mode=mode,**r)
        assert not states

def check(root,series,runs,out):
    base,trial=runs/"control",runs/"candidate"
    for name in ("original","sources"):
        assert (base/(name+".csv")).read_bytes()==(trial/(name+".csv")).read_bytes()
    clocks,original=check_states(root,series,base,last=292)
    assert len(clocks)==175 and len(original)==17500
    old=assess(base,original)
    new=assess(trial,original,old)
    table=[]
    for key,r in new.items():
        q=old[key]
        assert q["status"]!="resolved" or r["status"]=="resolved"
        fields={k:"" for k in SPECIES}
        if "final" in r and "final" in q:
            a,b=q["final"],r["final"]
            fields={k:abs(b[k]/a[k]-1) for k in SPECIES}
        table.append(dict(ordinary=q["status"],original_row=q["row"],original_reason=q["reason"],
                          **{k:v for k,v in r.items() if k!="final"},**fields))
    summary=[]
    for source in clocks:
        step=source["step"]
        batch=[r for r in table if r["step"]==step]
        assert len(batch)==100
        summary.append(dict(step=step,dt=source["dt"],ordinary=sum(r["ordinary"]=="resolved" for r in batch),
            solved=sum(r["status"]=="resolved" for r in batch),
            setup=sum(r["status"]=="setup" for r in batch),
            negative=sum(r["status"]=="nonpositive" for r in batch),
            midpoint=sum(r["status"]=="midpoint" for r in batch),
            endpoint=sum(r["status"]=="endpoint" for r in batch),
            signed=sum(bool(r["signed"]) for r in batch),
            **{k:sum(r[k]=="resolved" for r in batch) for k in ("be1","be2","be4")}))
    print(Counter((r["ordinary"],r["status"]) for r in table))
    print(Counter(r["negative"] for r in table if r["negative"]))
    print("corrections",sum(r["corrections"] for r in table))
    common=[k for k in old if old[k]["status"]=="resolved"]
    for run in (old,new):
        print("common stages", {name:sum(run[k][name] for k in common) for name in ("trials","iters")})
    print("max relative differences",{k:max(r[k] for r in table if r[k]!="") for k in SPECIES})
    for key in ("be1","be2","be4"):
        print(key,Counter(r[key] for r in table if r[key]))
    out.mkdir()
    save(out/"pulse.csv",list(pulse(runs/"tested")))
    save(out/"seeds.csv",list(audit_seeds(runs)))
    save(out/"cells.csv",table)
    save(out/"summary.csv",summary)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected RUN SERIES TRIALS NEW_RESULTS")
    check(*map(Path,sys.argv[1:]))
