"""Track the original ten moving faces inside the refined region of the cloud."""
import math
from pathlib import Path
import sys

from check_ion_clock import save, verify
from check_ion_mesh import BAND, GRIDS, LIMIT, check, subdivisions
from report_ion_mesh import first_after


def trace(run,name,reference,source,boundary,time):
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
        steps,_,_,bad,_=verify(run,source,boundary,LIMIT,stop,observe=record)
    else:
        _,steps,_,_,bad,_=check(run,name,reference,source,boundary,stop,observe=record)
    assert steps[-2]["time"]<time<=steps[-1]["time"]
    print(name,stop,len(bad),steps[-1]["time"],flush=True)
    return history


def study(root,source,boundary,out,time,grids):
    reference=root/"level2"/"step-1"
    data,peaks=[],[]
    masses={}
    for name in grids:
        run=root/("level2" if name=="base" else name)
        history=trace(run,name,reference,source,boundary,time)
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


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<7:
        raise SystemExit("Expected ROOT SOURCE BOUNDARY NEW_OUT TIME GRID...")
    study(*map(Path,sys.argv[1:5]),float(sys.argv[5]),sys.argv[6:])
