"""Check full LW solves after changing the linear metric at a common physical clock."""
import json
from pathlib import Path
import subprocess
import sys

from check_growth_window import trajectory
from check_mixed_lw import response
from check_line_seed_window import snapshot
from compare_cloud_states import compare, read
from compare_projection_window import records, save, summary
from lw_budget import paired_peaks, band
from refinement_cost import stamp


def verify(root, folder, out):
    provenance = json.loads((root/"provenance.json").read_text())
    assert provenance["git"]=="6607545c565d626c57a2536a90d3b4e5048c1388"
    assert provenance["threads"]=="1" and not (root/"changes.patch").stat().st_size
    work, profiles, exposure = [], [], []
    rows = list(records(root/"solver.csv"))
    assert rows
    for j, (row, weights) in enumerate(zip(rows, records(folder/"weights.csv"), strict=True)):
        i = int(row["step"])
        anchor = root/"ck"/f"ck_{i-1:09d}.h5"
        reference = root/"ck"/f"ck_{i:09d}.h5"
        _, (t,lo), state = read(anchor, precise=True)
        initial = dict(time_s=t, time_lo_s=lo)
        assert int(weights["step"])==i and int(weights["calls"])>0
        assert 0<int(weights["fewest"])<=int(weights["most"])<=2*len(state["T"])+1
        modes = ("warm", "control", "linear") if j==0 else ("control", "linear")
        for mode in modes:
            path = folder/f"{i}-{mode}"
            steps, end = trajectory(None,path,i-1,initial,[row],anchor=anchor,targets=[stamp(row,"time")])
            costs = list(records(path/"cost.csv"))
            totals = summary(mode, steps)
            assert totals["duration_s"]==float(row["dt_s"])
            assert float(steps[0]["proposal_s"])==totals["duration_s"]
            assert int(steps[0]["reuses"])==0
            assert len(costs)==len(steps)
            work.append(dict(step=i, **totals, newton=sum(int(r["accepted_newton"]) for r in steps),
                             allocated=sum(int(c["bytes"]) for c in costs),
                             compile_s=sum(float(c["compile_s"]) for c in costs)))
            if mode!="linear":
                subprocess.run(["h5diff","-q",reference,end],check=True)
                assert totals["gmres"]==int(row["gmres"]) and work[-1]["newton"]==int(row["newton"])
                assert totals["transfers"]==int(row["h2_transfers"])+int(row["h2_reuses"])
                assert float(steps[0]["err_est"])==float(row["error_estimate"])
                continue
            profiles.extend(dict(step=i,**r) for r in compare(reference,end))
            peaks = paired_peaks(reference,end)
            base, trial = snapshot(reference), snapshot(end)
            _, factor = band(base.config["radiation"]["edges_ev"])
            rate = max(abs(a*x-b*y) for a,b,x,y in zip(response(base), response(trial),
                       base.state["E_3"],trial.state["E_3"],strict=True))
            dt = float(row["dt_s"])
            exposure.append(dict(step=i,**peaks,dt_s=dt,unshielded_gap=dt*factor*peaks["max_abs"],
                                 shielded_gap=dt*rate))
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"profiles.csv",profiles)
    save(out/"exposure.csv",exposure)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
