"""Check the two coupled runs against the archived hot cloud refinement."""
import copy
from collections import Counter, defaultdict
import math
from pathlib import Path
import sys
from statistics import median

from check_core_lw import PARENT
from check_ir_workspace import SCRIPTS, energy, stages
from check_ir_restart import compare, rows, selected, save, digest
from check_ir_mixed_trial import mixed_contract
from check_lw_timing import measure
from check_scatter_window import clock


def bench(path,parts):
    groups=defaultdict(list)
    pairs=defaultdict(list)
    for row in rows(path):
        full,dual=(row[k]=="true" for k in ("full","dual"))
        assert all(row[k] in ("true","false") for k in ("full","dual"))
        assert not (full and dual)
        n,i,repeat,pos,old,new=map(int,(row[k] for k in
            ("step","stage","repeat","position","input","output")))
        assert 292<=n<=291+parts and i in (1,2) and 0<old and 0<new<=old+10100
        assert float(row["time"])>0 and float(row["gc"])>=0 and int(row["bytes"])>=0
        modes=("base","reserve","flight") if full else ("base","flight")
        assert 1<=repeat<=(3 if full else 4) and 1<=pos<=len(modes)
        assert row["mode"]==modes[(pos+repeat-2)%len(modes)]
        groups[full,dual,row["mode"]].append(row)
        pairs[n,i,full,dual,repeat].append(row)
    assert len(groups)==7 and len(pairs)==2*parts*(3+4+4)
    for (_,_,full,_,_),sequence in pairs.items():
        assert [int(r["position"]) for r in sequence]==list(range(1,4 if full else 3))
        assert len({(r["input"],r["output"]) for r in sequence})==1
    for (full,dual,mode),records in groups.items():
        assert len(records)==2*parts*(3 if full else 4)
        sequence=Counter(int(r["position"]) for r in records)
        assert len(set(sequence.values()))==1
        def values(key):
            return [float(r[key]) for r in records]
        yield dict(parts=parts,history=int(full),dual=int(dual),mode=mode,count=len(records),
                   input_median=median(values("input")),time_median=median(values("time")),
                   bytes_median=median(values("bytes")),seconds=math.fsum(values("time")),
                   gc=math.fsum(values("gc")),allocated=int(math.fsum(values("bytes"))))


def costs(name,leg):
    steps=rows(leg/"steps.csv")
    calls=rows(leg/"sweep_times.csv")
    assert [int(r["step"]) for r in steps]==list(range(292,300))
    assert len(calls)==sum(int(r["calls"]) for r in steps)
    for s in steps:
        n=int(s["step"])
        work=selected(leg,"work",n)
        seq=[r for r in calls if int(r["step"])==n]
        assert [int(r["call"]) for r in seq]==list(range(1,int(s["calls"])+1))
        assert sum(int(r["sweeps"]) for r in seq)==int(work["sweeps"])
        groups=defaultdict(list)
        for r in seq:
            assert float(r["theta"]) in (.5,1.) and r["history"] in ("true","false")
            assert 0<int(r["output"])<=int(r["input"])+10100
            assert float(r["time"])>0 and int(r["bytes"])>=0 and int(r["lanes"])>=0
            groups[r["history"],int(r["lanes"])].append(r)
        for (history,lanes),data in sorted(groups.items()):
            yield dict(run=name,step=n,history=int(history=="true"),lanes=lanes,calls=len(data),
                       sweeps=sum(int(r["sweeps"]) for r in data),
                       seconds=math.fsum(float(r["time"]) for r in data),
                       compile=math.fsum(float(r["compile_time"]) for r in data),
                       gc=math.fsum(float(r["gctime"]) for r in data),
                       allocated=sum(int(r["bytes"]) for r in data))


def samples(name,leg):
    # Inclusive counts for nested calls. Use the Julia wrapper for the
    # denominator so output, checkpointing and the profiler stay outside.
    frames=(("Trbdf2.jl","232","advance_step!"),
            ("H2Coupling.jl","169","_transfer!"),
            ("H2Formal.jl","248","_formal!"))
    counts={}
    for line in (leg/"profile-flat.txt").read_text().splitlines():
        parts=line.split(maxsplit=4)
        if len(parts)!=5 or not parts[0].isdigit():
            continue
        count,_,path,number,call=parts
        key=(Path(path).name,number,call.partition("(")[0])
        if key in frames:
            assert key not in counts
            counts[key]=int(count)
    advance,transfer,formal=(counts[k] for k in frames)
    assert 0<formal<=transfer<=advance
    return dict(run=name,advance=advance,transfer=transfer,formal=formal,
                transfer_fraction=transfer/advance,formal_fraction=formal/advance)


def lines(source,folder):
    """Match every timed line sweep to the exact archived input."""
    sizes=dict(pops=6300,Jbar=23100,Lstar=23100,β_eff=23100,J_eff=23100,
               Λ_net=100,Λ_coll=100,Λ_cont=100,luminosity=101)
    fields=rows(folder/"fields.csv")
    timings=rows(folder/"timings.csv")
    assert len(fields)==3*len(sizes) and len(timings)==12
    runs=(("leg",291,PARENT),("x8",299,source/"x8"),("x32",323,source/"x32"))
    for r,(name,step,path) in zip(rows(folder/"support.csv"),runs,strict=True):
        assert (r["run"],int(r["step"]))==(name,step)
        key=(name,str(step))
        sha=digest(path/f"checkpoint-{step}/stream.h5")
        data=[x for x in fields if (x["run"],x["step"])==key]
        assert {x["name"]:int(x["count"]) for x in data}==sizes
        assert all(x["checkpoint"]==sha and len(bytes.fromhex(x["sha"]))==32 for x in data)
        pairs=[x for x in timings if (x["run"],x["step"])==key]
        assert [int(x["pair"]) for x in pairs]==[1,2,3,4]
        for x in pairs:
            assert x["nz"]==x["rays"]=="100" and x["lines"]=="231"
            assert x["converged"]=="true" and 0<=float(x["max_dp"])<=1e-12
            assert x["base_bytes"]==x["trial_bytes"]
            assert all(0<float(x[k])<math.inf for k in ("base_s","trial_s","escape_erg_s"))
        for k in ("niters","max_dp","bins","escape_erg_s"):
            assert len({x[k] for x in pairs})==1
        bins=int(pairs[0]["bins"])
        total,active,local=map(int,(r[k] for k in ("total","active","local_bins")))
        assert 0<local<=active<=total==bins*100*101
        a,b=(median(float(x[k]) for x in pairs) for k in ("base_s","trial_s"))
        yield dict(run=name,step=step,bins=bins,omitted=1-active/total,base_s=a,trial_s=b,
                   saving=1-b/a,escape_erg_s=pairs[0]["escape_erg_s"])


def verify(source,folder,out):
    ref=source/"x8"
    base,trial=folder/"x8",folder/"packed/x8"
    target,=rows(source/"ref/steps.csv")
    assert target==rows(PARENT/"steps.csv")[-1]
    for f in (base,trial):
        assert (f.parent/"ref/steps.csv").read_bytes()==(source/"ref/steps.csv").read_bytes()
        assert stages(f)==stages(ref)
    _,original=mixed_contract(291,source/"ref",8,restart=(200,PARENT))
    new=copy.deepcopy(original)
    for name in ("ir_piece_storage.jl","ir_storage_trial.jl","ir_flight.jl"):
        new["methods"][name]=digest(SCRIPTS/name)
    checks,work,timing=[],[],[]
    for name,leg,contract in (("profile",base,original),("storage",trial,new)):
        for n in range(292,300):
            _,right=compare(ref,leg,n,contracts=(original,contract))
            energy(ref,leg,n)
            checks.append(dict(right,run=name))
        work.extend(costs(name,leg))
        warm=[r for r in work if r["run"]==name and r["step"]>292]
        stats=measure(name,leg,range(293,300),clock(selected(ref,"steps",292)))
        assert stats["ir_calls"]==sum(r["calls"] for r in warm)
        time=math.fsum(r["seconds"] for r in warm)
        allocated=sum(r["allocated"] for r in warm)
        assert 0<time<=stats["elapsed_s"] and 0<allocated<=stats["cumulative_bytes"]
        timing.append(dict(**stats,transport_s=time,transport_bytes=allocated,
                           fraction=time/stats["elapsed_s"],allocation_fraction=allocated/stats["cumulative_bytes"]))
    for k in ("step","call","theta","lanes","history","input","output","sweeps"):
        assert [r[k] for r in rows(base/"sweep_times.csv")]==[r[k] for r in rows(trial/"sweep_times.csv")]
    prescribed=[r for n in (8,32) for r in bench(folder/f"bench{n}.csv",n)]
    out.mkdir()
    profile=[samples("profile",base),samples("storage",trial)]
    for filename,data in (("equality",checks),("transport",work),("warm",timing),
                          ("prescribed",prescribed),("samples",profile)):
        save(out/(filename+".csv"),data)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected ORIGINAL REPLAYS LINE_PAIRS NEW_RESULTS")
    source,folder,pairs,out=map(Path,sys.argv[1:])
    verify(source,folder,out)
    save(out/"lines.csv",list(lines(source,pairs)))
