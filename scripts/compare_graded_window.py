"""Check two continuous replays against the original worker and report warm throughput."""
import argparse
import csv
import math
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(line for line in stream if line.endswith("\n")))


def compare(control, candidate, worker):
    a,b = rows(control),rows(candidate)
    if len(a)<2 or len(a)!=len(b):
        raise ValueError("Expected matching windows with at least one warmed step")
    first = int(a[0]["step"])
    reference = [r for r in rows(worker) if first<=int(r["step"])<first+len(a)]
    keys = dict(dt_used="dt_s",niters="newton",gmres="gmres",
                transfers="h2_transfers",reuses="h2_reuses")
    for i,(old,new,live) in enumerate(zip(a,b,reference,strict=True)):
        step = str(first+i)
        if not old["step"]==new["step"]==live["step"]==step:
            raise ValueError(f"Out of order at step {step}")
        for key in ("start_sha","end_sha","dt_next",*keys):
            if old[key]!=new[key] or (key in keys and old[key]!=live[keys[key]]):
                raise ValueError(f"Different {key} at step {step}")
        if i and a[i-1]["end_sha"]!=old["start_sha"]:
            raise ValueError(f"Disconnected checkpoints at step {step}")
        for r in (old,new):
            if (r["warmup"]!=str(i==0).lower() or (i and float(r["compile_s"])!=0)
                    or not 0<float(r["wall_s"])<math.inf or not 0<float(r["dt_used"])<math.inf):
                raise ValueError(f"Invalid timing at step {step}")
    def total(records,key):
        return math.fsum(float(r[key]) for r in records[1:])
    seconds = total(a,"dt_used")
    before,after = (total(r,"wall_s") for r in (a,b))
    return dict(first_warm_step=first+1,last_step=first+len(a)-1,physical_s=seconds,
                control_s=before,candidate_s=after,wall_saved_pct=100*(1-after/before),
                control_sim_s_per_s=seconds/before,candidate_sim_s_per_s=seconds/after,
                control_bytes=int(total(a,"bytes")),candidate_bytes=int(total(b,"bytes")))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control","candidate","worker"):
        parser.add_argument(name,type=Path)
    for key,value in compare(**vars(parser.parse_args())).items():
        print(key,value)
