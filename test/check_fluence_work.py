"""Check work, controller response and timing of the two independent cloud runs."""
import math
from pathlib import Path
import sys

from check_radiation_trace import rows, save
from cloud_prefix import clock_after


def totals(root, comparisons, candidate):
    records = [rows(root/f"{key}.csv")[:len(comparisons)] for key in ("steps","cost","restart")]
    previous = None
    elapsed, calls, gmres, newton, transfers, retries, allocation, seconds = [],0,0,0,0,0,0,[]
    for i, (pair, step, cost, restart) in enumerate(zip(comparisons,*records,strict=True),41):
        assert all(int(row["step"]) == i for row in (pair,step,cost,restart))
        dt = float(step["dt"])
        clock = (float(step["time"]),float(step["time_lo"]))
        offset = math.fsum([clock[0],clock[1],-float(pair["time"]),-float(pair["time_lo"])])
        assert offset == (float(pair["offset"]) if candidate else 0.)
        assert dt - float(pair["dt"]) == (float(pair["dt_change"]) if candidate else 0.)
        assert float(step["balance"]) <= 1e-6
        if previous is None:
            assert i == 41 and pair["same_time"] == "true"
            start = clock
        else:
            assert clock_after(previous,dt) == clock
            elapsed.append(float(cost["time"]))
            seconds.append(dt)
            calls += int(step["calls"])
            gmres += int(step["gmres"])
            newton += int(step["niters"])
            transfers += int(restart["transfers"])
            retries += int(restart["newton_rejections"]) + int(restart["error_rejections"])
            allocation += int(cost["bytes"])
        previous = clock
    interval = math.fsum([clock[0],clock[1],-start[0],-start[1]])
    assert interval == math.fsum(seconds)
    return dict(method="integrated" if candidate else "reference",first=42,last=i,interval=interval,
                seconds=math.fsum(elapsed),physical_per_wall=interval/math.fsum(elapsed),
                calls=calls,gmres=gmres,newton=newton,transfers=transfers,retries=retries,
                allocations=allocation,peak_rss=max(int(r["rss"]) for r in records[1]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    control, trial, folder = map(Path,sys.argv[1:])
    pairs = rows(folder/"comparison.csv")
    assert len(pairs) >= 2
    result = [totals(root,pairs,j) for j,root in enumerate((control,trial))]
    save(folder/"work.csv",result)
    print("Ratio of physical seconds per wall second",
          result[1]["physical_per_wall"]/result[0]["physical_per_wall"])
