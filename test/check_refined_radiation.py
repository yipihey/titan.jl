"""Check accepted substep radiation budgets against the managed one-bin step."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def check(trial, record):
    steps = read(trial/"substeps.csv")
    rows = read(trial/"radiation.csv")
    results = read(trial/"resolution.csv")
    first = results[0]
    ref = first["step"]
    saved, = (r for r in read(record/"radiation_budget.csv") if r["step"]==ref)
    assert first["bins"]==first["accepted"]=="1"
    assert all(rows[0][k]==v for k,v in saved.items())
    assert len(rows)==len(steps)==sum(int(r["accepted"]) for r in results)
    for a,b in zip(steps,rows,strict=True):
        assert (a["step"],a["bins"],a["bin"],a["dt_used"]) == (b["reference"],b["bins"],b["bin"],b["dt_s"])
        assert float(b["absolute_erg"])>=abs(float(b["signed_erg"]))
        assert float(b["relative"])==float(b["gross_erg"])/float(b["energy_erg"])
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("step","bins","accepted","signed_erg","absolute_erg","absolute_over_escape",
                     "imbalance_erg","peak_local_ratio","shell","group"))
    for r in results:
        assert all(r[k]==first[k] for k in ("step","time_s","time_lo_s"))
        group = [b for b in rows if b["bins"]==r["bins"]]
        assert len(group)==int(r["accepted"])
        assert [int(b["step"]) for b in group]==list(range(int(ref),int(ref)+len(group)))
        peak = max(group,key=lambda b:float(b["relative"]))
        signed,gross = (math.fsum(float(b[k]) for b in group) for k in ("signed_erg","absolute_erg"))
        writer.writerow((ref,r["bins"],len(group),signed,gross,gross/float(r["escaped_erg"]),
                         r["imbalance_erg"],peak["relative"],peak["shell"],peak["group"]))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(*map(Path,sys.argv[1:]))
