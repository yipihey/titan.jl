"""Check full LW solves after changing the linear metric at a common physical clock."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess

from check_growth_window import trajectory
from check_mixed_lw import response
from check_line_seed_window import snapshot
from cloud_prefix import file_digest
from compare_cloud_states import compare, read
from compare_projection_window import records, save, summary
from lw_budget import paired_peaks, band
from refinement_cost import stamp


def match_history(root, steps, history):
    """Tie both sides of each independent replay to the continuous history."""
    needed = {i for step in steps for i in (step-1,step)}
    with gzip.open(history,"rt") as stream:
        header = json.loads(next(stream))
        assert header["provenance"]==file_digest(root/"provenance.json")
        for i in range(header["end"]+1):
            record = json.loads(next(stream))
            assert record["step"]==i
            if i in needed:
                assert record["sha256"]==file_digest(root/"ck"/f"ck_{i:09d}.h5")
                needed.remove(i)
        assert not stream.read() and not needed


def verify(root, folder, out, history=None):
    provenance = json.loads((root/"provenance.json").read_text())
    assert provenance["git"] in ("6607545c565d626c57a2536a90d3b4e5048c1388",
                                 "829094450a96063e1a686579ca0192a8c74091a2")
    assert provenance["threads"]=="1" and not (root/"changes.patch").stat().st_size
    work, profiles, exposure = [], [], []
    # The first replay is warmed up. Its order can differ from the
    # chronological order of the saved steps, so join by step number.
    rows = {}
    for row in records(root/"solver.csv"):
        i = int(row["step"])
        assert i not in rows
        rows[i] = row
    assert rows
    if history is not None:
        match_history(root,rows,history)
    for j, weights in enumerate(records(folder/"weights.csv")):
        i = int(weights["step"])
        row = rows.pop(i)
        anchor = root/"ck"/f"ck_{i-1:09d}.h5"
        reference = root/"ck"/f"ck_{i:09d}.h5"
        _, (t,lo), state = read(anchor, precise=True)
        initial = dict(time_s=t, time_lo_s=lo)
        assert int(weights["calls"])>0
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
    assert not rows, "Missing linear trials"
    if (folder/"timers.csv").exists():
        for timing, result in zip(records(folder/"timers.csv"),work,strict=True):
            assert int(timing["step"])==result["step"] and timing["mode"]==result["path"]
            assert int(timing["transfers"])==result["transfers"] and int(timing["assemblies"])>0
            for name in ("setup_s","transfer_s"):
                result[name]=float(timing[name])
                assert 0<result[name]<float("inf")
            result["assemblies"]=int(timing["assemblies"])
            assert result["setup_s"]+result["transfer_s"]<=result["wall_s"]
    out.mkdir()
    save(out/"work.csv",work)
    save(out/"profiles.csv",profiles)
    save(out/"exposure.csv",exposure)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("root","folder","out","--history"):
        parser.add_argument(field,type=Path)
    verify(**vars(parser.parse_args()))
