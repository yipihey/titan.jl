"""Verify the dense mixed branch, its ordinary control, and a cold restart."""
from pathlib import Path
import copy
import math
from statistics import median
import subprocess
import sys

from check_ir_mixed_trial import audit, mixed_contract
from check_ir_restart import check_errors, compare, digest, rows, save, selected
from check_stream_red import BASE

ARCHIVED=BASE/"transition/mixed/early260/leg"
SCRIPTS=Path(__file__).resolve().parents[1]/"scripts"


def step_rows(folder,name,k):
    return [r for r in rows(folder/(name+".csv")) if int(r["step"])==k]


def energy(before,after,k):
    for name in ("errors","radiation_budget"):
        a=step_rows(before,name,k)
        assert a and a==step_rows(after,name,k)
    a,b=(selected(path,"line_work",k) for path in (before,after))
    files=[path/f"rows-{k}.h5" for path in (before,after)]
    for row,path in zip((a,b),files,strict=True):
        assert row.pop("rows")==digest(path)
        assert row["energy_observer"]==digest(SCRIPTS/"mixed_energy_observer.jl")
    assert a==b
    subprocess.run(["h5diff","-q",*files],check=True)


def stages(folder):
    # Every completed implicit stage records five groups in 100 shells.
    # Call numbers are local to a process and restart from one.
    records=rows(folder/"stages.csv")
    count=sum(len(check_errors(folder,int(r["step"]))) for r in rows(folder/"steps.csv"))
    assert len(records)==count*2*500
    for i,r in enumerate(records):
        assert int(r.pop("call"))==i//500+1
        assert float(r["theta"])==(0.5 if (i//500)%2==0 else 1.0)
        assert int(r["shell"])==i%500//5+1 and int(r["group"])==i%5+2
    return records


def repeated_hits(trial,measured):
    # The instrumented run recomputes every reused response in its own
    # transport scratch. Verify both the number and cost of these probes.
    assert stages(trial)==stages(measured)
    assert rows(trial/"midpoints.csv")==rows(measured/"midpoints.csv")
    for k in range(257,260):
        compare(trial,measured,k)
        energy(trial,measured,k)
        ledger=selected(trial,"reuse",k)
        assert ledger==selected(measured,"reuse",k)
        sample=step_rows(measured,"timings",k)
        n=int(ledger["hits"])
        assert [int(r["hit"]) for r in sample]==list(range(1,n+1))
        assert sum(int(r["passes"]) for r in sample)==int(ledger["sweeps"])
        assert all(float(r["dt"])>0 and float(r["theta"]) in (0.5,1.) for r in sample)
        assert all(0<float(r[name])<math.inf for r in sample for name in ("full","lookup"))
        assert all(float(r[name])==0 for r in sample for name in ("full_compile","lookup_compile"))
        direct=[float(r["full"]) for r in sample]
        lookup=[float(r["lookup"]) for r in sample]
        yield dict(step=k,hits=n,median_full_s=median(direct),median_lookup_s=median(lookup),
                   full_s=math.fsum(direct),lookup_s=math.fsum(lookup),
                   full_bytes=sum(int(r["full_bytes"]) for r in sample),
                   lookup_bytes=sum(int(r["lookup_bytes"]) for r in sample))


def run(root,out):
    ref=root/"reference"
    trial=root/"reuse"
    later=root/"resumed"
    _,old=mixed_contract(256,restart=(200,ARCHIVED),method="continuation")
    new=copy.deepcopy(old)
    script="mixed_ir_workspace.jl"
    new["methods"][script]=digest(SCRIPTS/script)
    out.mkdir()
    summary=[]
    proof=[]
    def verify_pair(left,right,k,**kwargs):
        labels=["archived" if p==ARCHIVED else p.name for p in (left,right)]
        for label,r in zip(labels,compare(left,right,k,**kwargs),strict=True):
            proof.append(dict(r,run=label))
        energy(left,right,k)
    for folder,start in ((ref,257),(trial,257),(later,258)):
        for name in ("cost","steps","work","restart","line_work","radiation_budget"):
            assert [int(r["step"]) for r in rows(folder/(name+".csv"))]==list(range(start,260))
    for k in range(257,260):
        verify_pair(ARCHIVED,ref,k)
        reuse=selected(trial,"reuse",k)
        a,b=(selected(path,"work",k) for path in (ref,trial))
        assert 0<=int(reuse["hits"])<int(reuse["requests"])<=int(a["calls"])
        assert 2*int(reuse["hits"])<=int(reuse["sweeps"])<=int(a["peak"])*int(reuse["hits"])
        verify_pair(ref,trial,k,contracts=(old,new),avoided=reuse)
        assert step_rows(ref,"midpoints",k)==step_rows(trial,"midpoints",k)
        x,y=(selected(path,"cost",k) for path in (ref,trial))
        r=selected(ref,"steps",k)
        summary.append(dict(step=k,dt=r["dt"],newton=r["niters"],gmres=r["gmres"],
            calls=a["calls"],eligible=reuse["requests"],hits=reuse["hits"],actual=b["calls"],
            sweeps=a["sweeps"],saved_sweeps=reuse["sweeps"],saved_inner=reuse["inner"],
            t0=x["time"],t1=y["time"],compile0=x["compile"],compile1=y["compile"],
            bytes0=x["bytes"],bytes1=y["bytes"],rss0=x["rss"],rss1=y["rss"]))
        if k>=258:
            verify_pair(trial,later,k)
            assert reuse==selected(later,"reuse",k)
            assert step_rows(trial,"midpoints",k)==step_rows(later,"midpoints",k)
    assert int(selected(ref,"restart",258)["error_rejections"])==1
    assert sum(int(r["hits"]) for r in summary)>0
    raw=stages(trial)
    assert raw==stages(ref)
    tail=stages(later)
    assert raw[-len(tail):]==tail
    save(out/"work.csv",summary)
    unique={}
    for r in proof:
        key=r["step"],r["run"]
        assert unique.setdefault(key,r)==r
    save(out/"equality.csv",list(unique.values()))
    audit(ARCHIVED,trial,256,259,out/"transport",origin=200,method="continuation",workspace=True)
    save(out/"timing.csv",list(repeated_hits(trial,root/"timed")))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected RUNS NEW_DIRECTORY")
    run(*map(Path,sys.argv[1:]))
