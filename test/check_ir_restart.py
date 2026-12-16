"""Compare an independently resumed IR step with its uninterrupted counterpart.

Require equality of the controller and scientific data, including the
material HDF5 nested in the restart. Cache hits and container sizes are
recorded separately and must reconcile with total requests and file sizes.
"""
from itertools import groupby
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

from check_ir_coupled import rows, save
from check_stream_closure import digest


def selected(folder,table,k):
    result, = [r for r in rows(folder/(table+".csv")) if int(r["step"])==k]
    return result


def complete_attempts(folder,step,attempts):
    """Match every rejection to an estimator evaluation or a midpoint retry."""
    from check_radiation_trace import GAMMA
    restart=selected(folder,"restart",step)
    count=1+int(restart["error_rejections"])
    trace=folder/"midpoints.csv"
    if not trace.exists() and len(attempts)!=count:
        # Older drivers did not save early radiation checks. Require
        # a matched replay before using its trace to explain the gap.
        replay=folder/"midpoint-replay"
        trace=replay/"midpoints.csv"
        assert trace.exists(), f"Missing midpoint evidence for step {step}"
        compare(folder,replay,step)
        assert [r for r in rows(folder/"errors.csv") if int(r["step"])==step]==[
            r for r in rows(replay/"errors.csv") if int(r["step"])==step]
    if not trace.exists():
        return list(range(1,count+1))
    checks=[r for r in rows(trace) if int(r["step"])==step]
    assert len(checks)==count and int(restart["newton_rejections"])==0
    completed=[]
    previous=None
    for i,r in enumerate(checks,1):
        dt=float(r["dt_s"])
        assert int(r["attempt"])==i and 0<dt<math.inf and float(r["tr_dt"])==GAMMA*dt
        if previous is not None:
            assert dt==previous/2  # Interior bisection, away from dt_min.
        erg,acoustic,frac,limit=map(float,(r["erg"],r["acoustic"],r["fraction"],r["limit"]))
        assert 0<=erg<math.inf and 0<acoustic<math.inf and erg/acoustic==frac
        assert limit==float(attempts[0][0]["rtol"]) and r["retry"]==str(frac>limit).lower()
        if frac>limit:
            previous=dt
        else:
            assert dt==float(attempts[len(completed)][0]["dt"])
            completed.append(i)
            previous=None
    assert len(completed)==len(attempts) and completed[-1]==count
    return completed


def check_errors(folder,step):
    from check_cloud_error import estimate
    data=[r for r in rows(folder/"errors.csv") if int(r["step"])==step]
    attempts=[list(g) for _,g in groupby(data,key=lambda r:r["dt"])]
    numbers=complete_attempts(folder,step,attempts)
    accepted=selected(folder,"steps",step)
    summary=[]
    for i,terms in enumerate(attempts,1):
        groups={r["family"]:r for r in terms}
        bands={f"E{g}" for g in range(1,7)}
        assert len(groups)==len(terms) and set(groups)==bands|{"E","rho","T","u","w","x","y"}
        for r in terms:
            estimate(r)
        peak=max(float(r["value"]) for r in terms)
        assert all(float(r["emax"])==peak and float(r["limit"])==1.2 for r in terms)
        assert all("E"+groups[k]["component"]==k for k in bands)
        assert float(groups["E"]["value"])==max(float(groups[k]["value"]) for k in bands)
        assert (peak<=1.2)==(i==len(attempts))
        leader=max((r for r in terms if r["family"] not in bands),key=lambda r:float(r["value"]))
        summary.append(dict(step=step,attempt=numbers[i-1],accepted=int(i==len(attempts)),dt=leader["dt"],
                            family=leader["family"],index=leader["k"],component=leader["component"],
                            peak=peak,IR=groups["E1"]["value"],LW=groups["E3"]["value"]))
    assert peak==float(accepted["err_est"]) and terms[0]["dt"]==accepted["dt"]
    return summary


def compare(left, right, step, *, contracts=None, avoided=None):
    def exact(a,b,*opts):
        subprocess.run(["h5diff","-q",*opts,a,b],check=True)
    assert left.resolve()!=right.resolve()
    snapshot=Path(f"step-{step}.h5")
    checkpoint=Path(f"checkpoint-{step}")/"stream.h5"
    records=[]
    labels=("uninterrupted","resumed") if contracts is None else ("short","extended")
    for label,folder in zip(labels,(left,right),strict=True):
        profile=folder/snapshot
        path=folder/checkpoint
        checksum=digest(path)
        assert checksum==(path.parent/"sha256").read_text().strip()
        restart=selected(folder,"restart",step)
        size=int(restart.pop("bytes"))
        assert size==path.stat().st_size
        calls=int(restart.pop("transfers"))
        hits=int(restart.pop("reuses"))
        assert calls>=0 and hits>=0
        restart["requests"]=calls+hits
        records.append(dict(step=step,run=label,transfers=calls,reuses=hits,bytes=size,
                            profile=digest(profile),checkpoint=checksum,angular=restart["angular"]))
        if folder==left:
            before=restart
        else:
            assert restart==before
    for name in ("steps","work"):
        if name=="work" and not any((p/"work.csv").exists() for p in (left,right)):
            continue
        a,b=selected(left,name,step),selected(right,name,step)
        if avoided is not None:
            assert int(avoided["step"])==step and contracts is not None
            for field in (("calls",) if name=="steps" else ("calls","sweeps","inner")):
                saved=int(avoided["hits" if field=="calls" else field])
                assert saved>=0
                b[field]=str(int(b[field])+saved)
        assert a==b
    if (right/"errors.csv").is_file() and (right/"work.csv").is_file():
        check_errors(right,step)
    exact(left/snapshot,right/snapshot)
    with TemporaryDirectory() as tmp:
        inputs=[p/checkpoint for p in (left,right)]
        exclude=["--exclude-path","/native"]
        if contracts is not None:
            # The schedule digest covers even the unused suffix.
            # Require each full expected contract before comparing all
            # other checkpoint fields and the embedded HDF5 data.
            from check_stream_red import snapshot as checked_snapshot
            for path,contract in zip(inputs,contracts,strict=True):
                checked_snapshot(path.parent,contract)
            exclude.extend(["--exclude-path","/contract"])
        exact(*inputs,*exclude)
        files=[Path(tmp)/name for name in ("a.h5","b.h5")]
        for source,dest in zip(inputs,files,strict=True):
            subprocess.run(["h5dump","-d","/native","-b","NATIVE","-o",dest,source],
                           check=True,stdout=subprocess.DEVNULL)
        exact(*files)
        for p,record in zip(inputs,records,strict=True):
            assert record["checkpoint"]==digest(p)
    return records


def refined_prefix(left,right,short,extended,parts):
    from check_ir_mixed_trial import mixed_contract
    old=rows(short/"steps.csv")
    new=rows(extended/"steps.csv")
    assert 0<len(old)<len(new) and new[:len(old)]==old and old[0]["step"]=="231"
    contracts=[mixed_contract(230,path,parts)[1] for path in (short,extended)]
    assert len(rows(left/"steps.csv"))==parts*len(old)
    for step in range(231,231+parts*len(old)):
        yield from compare(left,right,step,contracts=contracts)


if __name__=="__main__":
    if __debug__ and sys.argv[1:2]==["--errors"] and len(sys.argv)==5:
        folder=Path(sys.argv[2])
        steps=[int(r["step"]) for r in rows(folder/"steps.csv")]
        assert steps==list(range(steps[0],int(sys.argv[3])+1))
        assert set(steps)=={int(r["step"]) for r in rows(folder/"errors.csv")}
        save(Path(sys.argv[4]),[r for k in steps for r in check_errors(folder,k)])
        sys.exit(0)
    parts={"--half-prefix":2,"--quarter-prefix":4}
    if __debug__ and len(sys.argv)==7 and sys.argv[1] in parts:
        save(Path(sys.argv[6]),list(refined_prefix(*map(Path,sys.argv[2:6]),parts[sys.argv[1]])))
        sys.exit(0)
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected UNINTERRUPTED RESTARTED STEP NEW_CSV")
    save(Path(sys.argv[4]),compare(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])))
