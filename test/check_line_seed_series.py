"""Test the warm cost of H2 prediction between independently recorded clocks."""
from pathlib import Path
import subprocess
import sys

from check_line_seed_window import inspect, snapshot
from cloud_prefix import clock_after
from compare_cloud_states import compare, verify_same_start
from compare_projection_window import records, save
from refinement_cost import stamp


def verify(folder, reference, out):
    root = folder/"r96"
    previous, first, *remaining = records(root/"solver.csv")
    i = int(first["step"])
    assert int(previous["step"]) == i-1 and remaining
    def recorded(n):
        return root/"ck"/f"ck_{n:09d}.h5"
    goals = [stamp(first,"time")]
    for n, row in enumerate(remaining,i+1):
        dt = float(row["dt_s"])
        assert int(row["step"]) == n
        assert clock_after(goals[-1],dt) == stamp(row,"time")
        goals.extend([clock_after(goals[-1],dt/2), stamp(row,"time")])
    costs, delta = [], []
    for mode in ("native","mid"):
        case = folder/mode
        anchor = case/"initial.h5"
        verify_same_start(recorded(i-1),anchor,refine_lines=True)
        def tol(path):
            return snapshot(path).config["solver"]["h2_coupling_tol"]
        assert tol(anchor) == tol(recorded(i-1))/10
        trial = case/"series"
        cost, end = inspect(trial,mode,anchor,previous,remaining[-1],goals,warmup=1)
        costs.append(cost)
        assert cost["seeded"] == (len(goals)-1 if mode=="mid" else 0)
        warm = trial/f"trial-{i}.h5"
        other = reference/"tight"/f"{mode}-1-10"/warm.name
        subprocess.run(["h5diff","-q",warm,other],check=True)
        rows = list(records(trial/"sequence.csv"))
        restart = trial/f"trial-{rows[-2]['step']}.h5"
        _, resumed = inspect(case/"restart",mode,restart,rows[-2],remaining[-1],goals[-1:])
        subprocess.run(["h5diff","-q",end,resumed],check=True)
        for j in range(len(goals)):
            current = trial/f"trial-{i+j}.h5"
            if j%2==0:
                original = recorded(i+j//2)
                for diff in compare(original,current,refine_lines=True):
                    delta.append(dict(reference=original.stem,case=mode,step=i+j,**diff))
            if mode=="mid":
                for diff in compare(folder/"native"/"series"/current.name,current):
                    delta.append(dict(reference="native",case=mode,step=i+j,**diff))
    out.mkdir()
    save(out/"work.csv",costs)
    save(out/"profiles.csv",delta)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    verify(*map(Path,sys.argv[1:]))
