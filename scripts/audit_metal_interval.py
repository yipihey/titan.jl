"""Check paired Run 108 replays against checkpoint pins and report cumulative differences."""
import argparse
import csv
import math
from pathlib import Path

CLOUD = Path(__file__).resolve().parents[1]/"docs/verification/graded-transfer/cloud209"
DELTAS = ("clock_delta_s","max_K","central_K","max_rho_rel","max_xH2","max_pop")


def audit(rows, first, last, manifest):
    pins = {name:digest for digest,name in
            (line.split(maxsplit=1) for line in manifest.read_text().splitlines())}
    n = last-first+1
    if n < 2 or len(rows) != 2*n:
        raise ValueError("Need two complete intervals including warmup")
    cpu,hybrid = rows[:n],rows[n:]
    summary = {}
    for flag,run in (("false",cpu),("true",hybrid)):
        for i,row in enumerate(run):
            step = first+i
            if (int(row["step"]) != step or row["gpu"] != flag
                    or row["warmup"] != str(i==0).lower()):
                raise ValueError("Wrong order or warmup")
            if (row["initial_sha"] != pins[f"ck/ck_{first-1:09d}.h5"]
                    or row["reference_sha"] != pins[f"ck/ck_{step:09d}.h5"]):
                raise ValueError("Unpinned checkpoint")
            for k,v in row.items():
                if k not in ("gpu","warmup","initial_sha","reference_sha") and not math.isfinite(float(v)):
                    raise ValueError(f"Invalid {k}")
            if flag == "false" and any(float(row[k]) for k in DELTAS):
                raise ValueError("CPU differs from checkpoint")
            if not 0 <= float(row["closure"]) <= 1e-6:
                raise ValueError("Stage tolerance exceeded")
            if min(float(row[k]) for k in ("dt_used","dt_next","wall_s","transfers")) <= 0:
                raise ValueError("Nonpositive timestep or work")
            if i and row["dt_used"] != run[i-1]["dt_next"]:
                raise ValueError("Controller proposal changed in this replay")
        warm = run[1:]
        label = "hybrid" if flag=="true" else "cpu"
        totals = {k:math.fsum(float(r[k]) for r in warm) for k in
                  ("wall_s","dt_used","compile_s","bytes","gmres","niters","predictor_s")}
        totals["sim_s_per_wall_s"] = totals["dt_used"]/totals["wall_s"]
        summary[label] = totals
    offsets = []
    for a,b in zip(cpu,hybrid,strict=True):
        offsets.append(float(b["dt_used"])-float(a["dt_used"]))
        if math.fsum(offsets) != float(b["clock_delta_s"]):
            raise ValueError("Inconsistent two-part clock")
    summary["max_abs"] = {k:max(abs(float(r[k])) for r in hybrid) for k in DELTAS}
    for key in ("escaped_erg","held_erg","imbalance"):
        diff = math.fsum(float(b[key])-float(a[key]) for a,b in zip(cpu,hybrid))
        summary["delta_"+key] = diff
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("interval",type=Path)
    p.add_argument("first",type=int)
    p.add_argument("last",type=int)
    p.add_argument("--manifest",type=Path,default=CLOUD/"through528.sha256")
    args = p.parse_args()
    with args.interval.open() as stream:
        result = audit(list(csv.DictReader(stream)),args.first,args.last,args.manifest)
    for key,value in result.items():
        print(key,value)
