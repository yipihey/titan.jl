"""Compare accepted work and timings over a common warmed time interval.

The first native step is a cold replay. Both solutions must subsequently
use exactly the same physical grid and accept without a retry. Keep all
in-step compilation and diagnostic costs in elapsed time.
"""
import math
from pathlib import Path
import sys
from check_lw_chain import rows, solve_block
from check_lw_moments import write_rows
from cloud_prefix import clock_after


def selected(folder, name, steps):
    data = [r for r in rows(folder/(name+".csv")) if int(r["step"]) in steps]
    assert [int(r["step"]) for r in data]==list(steps)
    return data


def measure(label, folder, steps, clock):
    data = selected(folder,"steps",steps)
    timers = selected(folder,"cost",steps)
    restarts = selected(folder,"restart",steps)
    for step,cost,restart in zip(data,timers,restarts,strict=True):
        assert float(cost["time"])>0 and float(cost["compile"])>=0
        assert int(cost["bytes"])>0 and int(cost["rss"])>0
        assert float(step["dt"])>0
        clock = clock_after(clock,float(step["dt"]))
        assert clock==(float(step["time"]),float(step["time_lo"]))
        assert restart["error_rejections"]==restart["newton_rejections"]=="0"
    def total(table,name):
        return math.fsum(float(r[name]) for r in table)
    return dict(mode=label,first=steps.start,last=steps.stop-1,
                duration_s=total(data,"dt"),elapsed_s=total(timers,"time"),
                compilation_s=total(timers,"compile"),
                cumulative_bytes=sum(int(r["bytes"]) for r in timers),
                peak_process_rss=max(int(r["rss"]) for r in timers),
                newton=sum(int(r["niters"]) for r in data),
                gmres=sum(int(r["gmres"]) for r in data),
                ir_calls=sum(int(r["calls"]) for r in data),
                transfers=sum(int(r["transfers"]) for r in restarts),
                reuses=sum(int(r["reuses"]) for r in restarts),
                escaped_erg=total(data,"escaped_erg"))


def compare(original, trial):
    data = rows(trial/"steps.csv")
    assert len(data)>1
    first,last = int(data[0]["step"]),int(data[-1]["step"])
    window = range(first,last+1)
    reference = selected(original,"steps",window)
    for a,b in zip(reference,data,strict=True):
        assert a["step"]==b["step"]
        for key in ("dt","time","time_lo"):
            if float(a[key])!=float(b[key]):
                raise ValueError(f"Cannot compare timings at step {a['step']}. "
                                 f"Reference {key}={a[key]}, trial {key}={b[key]}.")
    clock = (float(data[0]["time"]),float(data[0]["time_lo"]))
    warm = window[1:]
    return [measure("original",original,warm,clock),measure("native",trial,warm,clock)]


def corrections(trial, first, last):
    """Count solves beyond a single update, without altering any tolerances.

    Each recorded iteration solves a linear system, even the final
    verification when its proposed correction is never applied.
    """
    final,_=solve_block(trial)
    groups={phase:[] for phase in ("initial","prediction","verification")}
    checks=rows(trial/"verification.csv")
    assert len(final)==len(checks)
    for i,row in enumerate(checks,1):
        step,solve=row["step"],row["solve"]
        assert int(solve)==i and row["pass"]=="1" and row["status"]=="resolved"
        if not first<=int(step)<=last:
            continue
        key=step,solve,"recorded"
        start="recorded"
        if row["theta"]=="1.0":
            start="midpoint"
            initial,_=solve_block(trial/f"initial-{solve}")
            assert list(initial)==[key]
            groups["initial"].append(initial[key])
        groups["prediction"].append(final[step,solve,start])
        verified,_=solve_block(trial/f"check-{solve}",0)
        assert list(verified)==[key]
        groups["verification"].append(verified[key])
    for phase,records in groups.items():
        assert {int(r["step"]) for r in records}==set(range(first,last+1))
        assert all(r["status"]=="resolved" for r in records)
        counts=[int(r["iter"]) for r in records]
        yield dict(first=first,last=last,phase=phase,blocks=len(counts),
                   zero=counts.count(0),one=counts.count(1),more=sum(n>1 for n in counts),
                   updates=sum(counts),linear_solves=sum(counts)+len(counts),
                   beyond_one=sum(max(0,n-1) for n in counts))


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (4,5):
        raise SystemExit("Enable assertions and supply SERIES TRIAL OUTPUT [BLOCK_COUNTS]")
    trial=Path(sys.argv[2])
    timing=compare(Path(sys.argv[1]),trial)
    if len(sys.argv)==5:
        counts=list(corrections(trial,timing[1]["first"],timing[1]["last"]))
        write_rows(Path(sys.argv[4]),counts)
    write_rows(Path(sys.argv[3]),timing)
