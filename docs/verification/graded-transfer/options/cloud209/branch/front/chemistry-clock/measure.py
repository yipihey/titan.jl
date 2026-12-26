"""Compare identical-clock chemistry replays from the two Julia drivers."""
from pathlib import Path
from math import fsum, isclose, isfinite
from statistics import median
import sys

from compare_cloud_states import compare
from graded_crossing import crossing, write
from graded_timestep import read


def report(replay, out):
    records = read(out/"passage.csv")
    samples, summary, shocks = [], [], []
    advance = (replay/"origin.csv").exists()
    labels = ("control", "trial")
    if advance:
        trial_start = int(read(replay/"origin.csv")[0]["step"])
        if trial_start == 1053:
            labels += ("tight",)
        elif trial_start != 1186:
            raise ValueError("Unknown continuation checkpoint")
    if {r["label"] for r in records} != set(labels):
        raise ValueError("Missing or unexpected trajectory")
    for label in labels:
        rows = [{k:float(v) for k,v in r.items() if k!="label"}
                for r in records if r["label"]==label]
        start, stop = int(rows[0]["step"]), int(rows[-1]["step"])
        if [r["step"] for r in rows] != list(range(start,stop+1)) or rows[0]["elapsed"] != 0:
            raise ValueError("Nonconsecutive frames")
        durations = [r["dt"] for r in rows[1:]]
        seconds = rows[-1]["elapsed"]
        if min(durations)<=0 or not isclose(fsum(durations),seconds,rel_tol=1e-14):
            raise ValueError("Duration mismatch")
        if label=="control":
            origin = rows[0]
            end = seconds
        elif (not advance and origin!=rows[0]) or end!=seconds:
            raise ValueError("Different initial samples or final clocks")
        if label=="trial":
            if advance and start != trial_start:
                raise ValueError("Trial starts at the wrong checkpoint")
            trial_stop = stop
        if advance:
            radii = [r["R_accretion_shock"] for r in rows]
            if any(not isfinite(r) or r<=0 for r in radii):
                raise ValueError("Unresolved shock marker")
            for a,b in zip(rows,rows[1:]):
                if a["R_accretion_shock"] != b["R_accretion_shock"]:
                    shocks.append(dict(label=label, old=a["R_accretion_shock"],
                                       new=b["R_accretion_shock"], lower=a["elapsed"],
                                       upper=b["elapsed"]))
        summary.append(dict(label=label,steps=len(durations),seconds=seconds,
                            mean_dt=seconds/len(durations),median_dt=median(durations),
                            min_dt=min(durations),max_dt=max(durations)))
        for level in (0.1,0.05,0.025,0.01,0.005):
            a,b,t = crossing(rows,"x",level)
            samples.append(dict(label=label,level=level,lower=a["elapsed"],
                                interpolated=t,upper=b["elapsed"]))
    states = list(compare(replay/"control.h5",replay/f"step-{trial_stop}.h5"))
    write(out/"crossings.csv",samples)
    write(out/"state.csv",states)
    write(out/"summary.csv",summary)
    if advance:
        write(out/"shocks.csv",shocks)


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
