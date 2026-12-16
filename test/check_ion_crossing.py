"""Time and magnitude of viscous heating at fixed Lagrangian masses in Run 69 trials."""
import math
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from check_ion_approach import compare, inputs, measure
from check_ion_paired import Replay, lw_limits
from check_ion_radhydro import C, records, save


class Regression(Replay):
    """Identify known failed checks. Only retain science comparisons through 293."""
    expected={(293,4,6),(295,3,5),(295,4,5),(295,4,6),(297,1,6),(300,3,6),(301,4,6)}

    def __init__(self,rate):
        super().__init__(rate)
        self.failed=[]

    def record_failure(self,s,k,g,error,bound,ref,field,flux,energy,area,v,old,new,mass):
        assert k==98 and s["N"]==4 and (s["n"],s["i"],g) in self.expected
        assert math.isfinite(error) and error>bound>0
        dt=s["dt"]
        volume=mass[k]/new[k]["rho"]
        a=field[g][k]
        row=dict(n=s["n"],i=s["i"],k=k+1,g=g,error=error,bound=bound,
                 original=a["div"],reference=ref,dt=dt,volume=volume,
                 drift=energy[g][k]*mass[k]*new[k]["dv"])
        for side,j in (("inner",k-1),("outer",k)):
            l,h=field[g][j:j+2]
            rl,x,rh=(b["r"] for b in new[j-1:j+2])
            dl,dh=(b["rho"] for b in new[j:j+2])
            assert (dl*l["chi"]*(x-rl)+dh*h["chi"]*(rh-x))/2>=1
            assert l["dipole"]==0
            f=(l["f"]+h["f"])/2
            q=((x+rh)/(x+rl))**(.5*(3*f-1)/f)
            ml,mr=mass[j:j+2]
            initial=(ml+mr)/((old[j]["rho"]+old[j+1]["rho"])*C*dt)
            coeffs=dict(ml=ml,mr=mr,area=area[j+1],speed=v[j+1],chi=l["opacity"],
                        initial=initial,inertia=(ml+mr)/((dl+dh)*C*dt),
                        left=l["f"]*l["E"]/q,right=q*h["f"]*h["E"],
                        F=l["F"],prior=flux[g][j],work=l["work"])
            row.update({side+"_"+key:value for key,value in coeffs.items()})
        self.failed.append(row)


def continuation(first,second,joined,split):
    """Join raw observations from a checkpoint continuation in scratch space."""
    assert (first/f"checkpoint-{split}").is_dir()
    assert not (second/f"checkpoint-{split}").exists()
    shutil.copytree(first,joined)
    for src in second.iterdir():
        dst=joined/src.name
        if src.is_dir():
            shutil.copytree(src,dst)
        elif not dst.exists():
            assert src.name=="reject.csv"
            shutil.copyfile(src,dst)
        else:
            assert src.name not in ("start.csv","bath.csv")
            with src.open("rb") as after,dst.open("rb") as before,dst.open("ab") as out:
                assert next(before)==next(after)
                shutil.copyfileobj(after,out)
    # The full audit checks shell histories, state digests, step labels,
    # governing equations and the original contract across the split.


def timing(steps,heat):
    """Bound the median time by accepted endpoints. No within-step profile is known."""
    assert len(steps)==len(heat) and min(heat)>=0
    total=math.fsum(heat)
    if not total:
        return dict(t50_lo=None,t50_hi=None)
    t=0.
    for j,s in enumerate(steps):
        if math.fsum(heat[:j+1])>=total/2:
            return dict(t50_lo=t,t50_hi=t+s["dt"])
        t+=s["dt"]
    raise AssertionError("Unbracketed median")


def study(runs,series,boundary,out,*,legacy_tail=None):
    args=inputs(series,boundary)
    end=293 if legacy_tail else 303
    thermal=[]
    detail=[]
    limits=[]
    differences=[]
    history=[]
    previous=None
    with TemporaryDirectory() as tmp:
        full=runs/"260-4"
        if legacy_tail:
            full=Path(tmp)/"complete"
            continuation(runs/"260-4",legacy_tail,full,278)
        for parts in (1,2,4):
            trial=full if parts==4 else runs/f"260-{parts}"
            replay=Regression(args[3]) if legacy_tail and parts==4 else Replay(args[3])
            steps,profiles,cost=measure(trial,260,parts,303,*args,replay_work=replay)
            if isinstance(replay,Regression):
                failed=replay.failed
                assert [(r["n"],r["i"],r["g"]) for r in failed]==sorted(replay.expected)
            # Truncate every physical table to the last common verified clock.
            profiles={j:x for j,x in profiles.items() if j<=end}
            steps=[s for s in steps if s["n"]<end]
            history.extend(dict(parts=parts,**s) for s in steps)
            limits.extend(dict(parts=parts,**r) for r in lw_limits(trial,cost))
            if previous is not None:
                differences.extend(dict(coarse=parts//2,fine=parts,**r)
                                   for r in compare(260,previous,profiles))
            previous=profiles
            start=list(records(trial,"start"))
            last=[a for a in records(trial,"gas") if a["n"]==end-1 and a["i"]==a["N"]]
            assert len(last)==len(start)==len(replay.gains)
            for k in sorted(replay.gains):
                gains=replay.gains[k][:len(steps)]
                losses=replay.losses[k][:len(steps)]
                heat=[row["viscosity"] for row in gains]
                total={key:math.fsum(row[key] for row in gains) for key in gains[0]}
                a,b=start[k-1],last[k-1]
                assert a["k"]==b["k"]==k
                scale=abs(a["energy"])+abs(b["energy"])+math.fsum(abs(x["stored"]) for x in gains)
                assert abs(math.fsum((a["energy"],total["stored"],-b["energy"])))<=2*math.ulp(scale)
                if 19<=k<=23:
                    for s,g,loss in zip(steps,gains,losses,strict=True):
                        detail.append(dict(parts=parts,k=k,n=s["n"],i=s["i"],N=s["N"],
                                           dt=s["dt"],seconds=s["seconds"],**g,**loss))
                sums={key:math.fsum(row[key] for row in losses) for key in losses[0]}
                until=lambda end:math.fsum(x for s,x in zip(steps,heat) if s["n"]<end)
                thermal.append(dict(parts=parts,k=k,**total,**sums,
                                    until278=until(278),until292=until(292),
                                    **timing(steps,heat)))
    out.mkdir()
    if legacy_tail:
        save(out/"failures.csv",failed)
    for name,rows in (("steps",history),("comparison",differences),("limits",limits),
                      ("heating",thermal),("front",detail)):
        save(out/(name+".csv"),rows)


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (5,6):
        raise SystemExit("Expected RUNS [LEGACY_CONTINUATION] SERIES BOUNDARY NEW_OUT")
    root,*tail,series,boundary,out=map(Path,sys.argv[1:])
    study(root,series,boundary,out,legacy_tail=tail[0] if tail else None)
