"""Track the original ten moving faces inside the refined region of the cloud."""
import argparse
import math
from pathlib import Path
import sys

from check_ion_clock import read_clock, save, verify
from check_ion_mesh import BAND, GRIDS, LIMIT, check, subdivisions
from check_ion_paired import lw_blockers
from report_ion_mesh import first_after


def attempts(run,name,steps,limit):
    """Separate pressure cuts after convergence from unfinished Newton solves."""
    for s in steps:
        n=s["step"]
        for i in range(1,s["attempt"]+1):
            accepted=i==s["attempt"]
            path=run/(f"step-{n}" if accepted else f"rejected-{n}-{i}")
            clock=read_clock(path) if (path/"clock.csv").exists() else None
            counts=lw_blockers(path)
            if accepted:
                assert counts["above_target"]==s["work"]
            yield dict(case=name,limit=limit,step=n,attempt=i,accepted=accepted,
                       time=clock["time"] if clock else None,
                       time_lo=clock["time_lo"] if clock else None,
                       dt=clock["dt"] if clock else None,kind=clock["kind"] if clock else "solver",
                       zone=int(clock["zone"]) if clock else None,
                       peak=clock["peak"] if clock else None,**counts)


def trace(run,name,reference,source,boundary,time,limit):
    parts=1 if name=="base" else GRIDS[name][0]
    history={k:[] for k in range(1,BAND.start)}
    def record(step,old,new,mass,halo,gains):
        start=0
        for k,series in history.items():
            stop=start+subdivisions(k,parts,name=="g8")
            inner,outer=new[stop-1:stop+1]
            m=math.fsum(mass[start:stop])
            def mean(key):
                return math.fsum(mass[j]*gains[j][key] for j in range(start,stop))/m
            # Use the two native pressures that enter this face's stencil.
            # Work and heat cover the full original mass interval.
            series.append(dict(case=name,k=k,face=stop,step=step["step"],time=step["time"],
                time_lo=step["time_lo"],mass=math.fsum(mass[:stop]),radius=inner["r"],
                u=inner["u"],p_in=inner["pressure"],p_out=outer["pressure"],
                compression=mean("compression"),viscosity=mean("viscosity"),stored=mean("stored")))
            start=stop
    stop=first_after(run,time)
    if name=="base":
        steps,_,_,bad,_=verify(run,source,boundary,limit,stop,observe=record)
    else:
        _,steps,_,_,bad,_=check(run,name,reference,source,boundary,stop,observe=record,limit=limit)
    assert steps[-2]["time"]<time<=steps[-1]["time"]
    print(name,stop,len(bad),steps[-1]["time"],flush=True)
    return history,attempts(run,name,steps,limit)


def study(root,source,boundary,out,time,grids,limit=LIMIT):
    reference=root/"level2"/"step-1"
    data,peaks,effort=[],[],[]
    masses={}
    for name in grids:
        run=root/("level2" if name=="base" else name)
        history,trials=trace(run,name,reference,source,boundary,time,limit)
        effort.extend(trials)
        for k,rows in history.items():
            data.extend(rows)
            # The bracket sample beyond the requested time is published
            # for context, but cannot set an extremum in the interval.
            prefix=[r for r in rows if r["time"]<=time]
            peak=max(prefix,key=lambda r:r["u"])
            m=masses.setdefault(k,peak["mass"])
            assert all(math.isclose(m,r["mass"],rel_tol=64*sys.float_info.epsilon) for r in rows)
            peaks.append(dict(case=name,k=k,face=peak["face"],mass=peak["mass"],step=peak["step"],
                time=peak["time"],u_max=peak["u"],u_min=min(r["u"] for r in prefix),
                positive=sum(r["u"]>0 for r in prefix),
                viscosity=math.fsum(r["viscosity"] for r in prefix),
                compression=math.fsum(r["compression"] for r in prefix),
                stored=math.fsum(r["stored"] for r in prefix)))
    out.mkdir()
    save(out/"history.csv",data)
    save(out/"peaks.csv",peaks)
    save(out/"attempts.csv",effort)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","source","boundary","out"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("time",type=float)
    parser.add_argument("grids",nargs="+",choices=("base",*GRIDS))
    parser.add_argument("--limit",type=float,default=LIMIT,help="Expected mechanical change limit")
    study(**vars(parser.parse_args()))
