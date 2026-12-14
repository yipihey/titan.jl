"""Check coupled one-step comparisons at the archived Run 57 clocks.

python3 -B test/check_rounding_intervals.py RUN PIN_DIR ORIGINAL REVISED OUT
"""
from pathlib import Path
import sys

from check_radiation_trace import rows, save
from cloud_prefix import pinned_provenance, clock
from compare_cloud_states import compare

STEPS = (280,321,328)


def audit(root,pin,original,revised,out):
    pinned_provenance(root,pin/"prefix.sha256",sorted({0,*STEPS,*(i-1 for i in STEPS)}))
    history = {int(r["step"]):r for r in rows(pin/"solver.csv")}
    results,changes = [],[]
    for i in STEPS:
        ref = root/"ck"/f"ck_{i:09d}.h5"
        step,t,dt,lo = clock(ref,precise=True)
        assert step==i and dt==float(history[i]["dt_s"])
        controls = []
        for label,folder in (("original",original),("revised",revised)):
            source = folder/str(i)
            end = source/"bins-1.h5"
            trial, = rows(source/"substeps.csv")
            rad, = rows(source/"radiation.csv")
            assert clock(end,precise=True)==(i,t,dt,lo)
            assert int(trial["step"])==int(rad["step"])==i and trial["mode"]=="trbdf2"
            assert float(trial["dt_used"])==float(rad["dt_s"])==dt
            assert float(trial["dE_tot"])+float(trial["flux_work"])-float(trial["src_net"])==float(trial["imbalance"])
            controls.append([trial[k] for k in ("from_s","from_lo_s","proposal_s","cap_s")])
            delta = list(compare(ref,end))
            if label=="original" and any(r["changed"] for r in delta):
                raise ValueError(f"Control state mismatch at step {i}")
            if label=="revised":
                changes += [dict(step=i,**r) for r in delta]
            results.append(dict(step=i,label=label,time_s=t,time_lo_s=lo,dt_s=dt,
                                newton=trial["niters"],gmres=trial["gmres"],
                                residual_erg=trial["imbalance"],escaped_erg=trial["escaped_erg"],
                                signed_radiation_erg=rad["signed_erg"],absolute_radiation_erg=rad["absolute_erg"]))
        assert controls[0]==controls[1]
    out.mkdir()
    save(out/"intervals.csv",results)
    save(out/"fields.csv",changes)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
