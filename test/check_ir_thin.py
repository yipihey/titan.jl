"""Check Run 66 angle histories and paired warm timings for both sweep paths."""
from collections import defaultdict
from hashlib import sha256
import math
from pathlib import Path
from statistics import median
import sys

from check_radiation_trace import rows, save


def verify_sweeps(reference, trial, out):
    for r,s in zip(rows(reference/"checked.csv"),rows(trial/"history.csv"),strict=True):
        assert (r["step"],r["angular"]) == (s["step"],s["angular"])
    timings = defaultdict(list)
    for row in rows(trial/"timings.csv"):
        key = int(row["step"]),row["dual"],int(row["part"])
        pairs = timings[key]
        assert int(row["repeat"]) == len(pairs)+1
        pairs.append(tuple(float(row[k]) for k in ("direct","short")))
    steps = sorted({k for k,_,_ in timings})
    assert steps and len(timings)==4*len(steps)
    summary = []
    for dual in ("false","true"):
        def report(k,data):
            assert all(0 < t < math.inf for pair in data for t in pair)
            direct,short = zip(*data)
            summary.append(dict(step=k,dual=dual,pairs=len(data),direct_s=median(direct),
                                short_s=median(short),faster=sum(b<a for a,b in data),
                                median_saved_fraction=median(1-b/a for a,b in data)))
        all_pairs = []
        for k in steps:
            a,b = (timings[k,dual,part] for part in (1,2))
            assert len(a)==len(b)==8
            report(k,a+b)
            all_pairs.extend(a+b)
        report("all",all_pairs)
    save(out,summary)


def verify_legs(reference, trial, out):
    source = Path(__file__).resolve().parents[1]/"scripts"
    results = []
    for name in ("direct","short"):
        directory = trial/name
        for v,r in zip(rows(directory/"verified.csv"),rows(reference/"leg/parent-stages.csv")[::2]
                       + rows(reference/"leg/stages.csv")[:4:2],strict=True):
            assert v["variant"]==name and (v["step"],v["angular"])==(r["step"],r["angular"])
            for key,script in (("driver","cloud_stream_short"),("polynomial","ir_thin_polynomials")):
                assert v[key]==sha256((source/(script+".jl")).read_bytes()).hexdigest()
        timing = rows(directory/"timed/cost.csv")
        steps = rows(directory/"timed/steps.csv")
        assert steps==rows(reference/"leg/steps.csv")[:2]
        for s,t in zip(steps,timing,strict=True):
            assert s["step"]==t["step"] and 0 <= float(t["compile"]) < float(t["time"])
            results.append(dict(variant=name,**t))
    save(out,results)


if __name__ == "__main__":
    reference,trial,out = map(Path,sys.argv[1:4])
    verify_sweeps(reference,trial,out)
    if len(sys.argv)>4:
        verify_legs(reference,trial,Path(sys.argv[4]))
