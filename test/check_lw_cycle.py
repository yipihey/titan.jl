"""Check LW leverage and matched-time costs in the Run 96 retry cycle and Run 97."""
import math
from itertools import groupby
from pathlib import Path
import sys

from check_growth_window import trajectory
from check_native_cloud_lw import time_terms
from compare_cloud_states import compare
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp


def estimates(folder):
    terms = records(folder/"errors.csv")
    batches = groupby(terms,lambda r:int(r["step"]))
    for row,(step,attempts) in zip(records(folder/"sequence.csv"),batches,strict=True):
        assert int(row["step"])==step
        groups = groupby(attempts,lambda r:float(r["dt"]))
        count = int(row["rejected_error"])+1
        for i,(dt,group) in enumerate(groups,1):
            values = list(group)
            result = time_terms(values,dt)
            peak, = (r for r in values if r["family"]==result["winner"])
            assert i<=count and (result["error"]<=1.2)==(i==count)
            if i==count:
                assert dt==float(row["dt_s"]) and result["error"]==float(row["err_est"])
            yield dict(case=folder.name,step=step,dt=dt,index=int(peak["k"]),**result)
        assert i==count


def report(root,out):
    history = list(records(root/"history.csv"))
    assert [int(r["step"]) for r in history]==list(range(711,826))
    for i,row in enumerate(history):
        assert row["mode"]=="trbdf2" and int(row["rejected_newton"])==0
        assert int(row["rejected_error"])==int(i%6==0)
    before,initial = records(root/"r96/solver.csv")
    assert before==history[818-711] and initial==history[819-711]
    ref = reference_window(root/"window",818,824,slice_clock=stamp(before,"time"))
    assert all(all(row[k]==v for k,v in base.items())
               for row,base in zip(ref,history[819-711:825-711],strict=True))
    trial,end = trajectory(root/"r96",root/"cap",818,before,ref)
    a,b = [(float(r["dt_s"]),float(r["error_estimate"])) for r in history[817-711:819-711]]
    for r in trial:
        limit = 0.9*min(h/math.sqrt(e) for h,e in (a,b))
        cap = float(r["cap_s"])
        assert 0<float(r["dt_s"])<=cap<=limit
        if r is trial[0]:
            assert cap==limit<float(r["proposal_s"])
        a,b = b,(float(r["dt_s"]),float(r["err_est"]))
    costs = [summary("original",ref),summary("cap",trial)]
    assert math.isclose(costs[0]["duration_s"],costs[1]["duration_s"],rel_tol=2*sys.float_info.epsilon)
    out.mkdir()
    save(out/"work.csv",costs)
    save(out/"profiles.csv",compare(root/"r96/ck/ck_000000824.h5",end))
    folders = [root/"trial"/("347-"+m) for m in ("warm","control","linear")]
    save(out/"estimates.csv",(r for f in [*folders,root/"cap"] for r in estimates(f)))


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    report(*map(Path,sys.argv[1:]))
