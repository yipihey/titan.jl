"""Locate limiting estimates relative to the diagnosed shock and account for retries.

Use an Eulerian cloud with native curvature, midpoint and stage ledgers.
Only a single failed error check per step can be assigned a GMRES cost
from the aggregate difference without a separate iteration trace.
"""
import csv
from itertools import groupby
from pathlib import Path
import sys
import tomllib

from cloud_prefix import collect, check_estimates
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import save


def work(s,stages,peaks,midpoints):
    step = int(s["step"])
    check(s["mode"]=="trbdf2" and int(s["rejected_newton"])==0 and
          int(s["rejected_error"])==len(peaks)-1 and len(peaks) in (1,2),
          "Cannot isolate rejected work")
    check_estimates(peaks,s)
    check(len(midpoints)==len(peaks) and all(
        int(m["step"])==step==int(p["step"]) and m["check"]==p["check"] and
        m["retry"]=="false" and float(m["dt_s"])==float(p["dt_s"])
        for m,p in zip(midpoints,peaks,strict=True)),"Different TR checks")
    check([(int(r["step"]),r["stage"]) for r in stages]==[(step,"midpoint"),(step,"endpoint")]
          and sum(int(r["newton"]) for r in stages)==int(s["newton"]),"Different accepted stages")
    accepted = sum(int(r["gmres"]) for r in stages)
    rejected = int(s["gmres"])-accepted
    check(accepted>=0 and rejected>=0 and (len(peaks)==2 or rejected==0),"Unexplained work")
    return rejected,accepted


def interval(root,start,stop):
    check(tomllib.loads((root/"config.toml").read_text())["mesh"]["mode"]=="eulerian",
          "Expected fixed grid")
    tables = collect(root,stop,start=start)
    def rows(name):
        return list(csv.DictReader(tables[name+".csv"].decode().splitlines()))
    def groups(name):
        return [list(g) for _,g in groupby(rows(name),lambda r:int(r["step"]))]
    grid = read(checkpoint(root,start))[2]["r"]
    check(grid[0]==0 and grid==read(checkpoint(root,stop))[2]["r"],"Grid changed")
    radii = [r/6.957e10 for r in grid]
    diag = rows("diagnostics")
    for s,a,b,stages,peaks,midpoints in zip(rows("solver"),diag[:-1],diag[1:],groups("h2_stages"),
            groups("step_errors"),groups("radiation_midpoints"),strict=True):
        rejected,accepted = work(s,stages,peaks,midpoints)
        before,after = [radii.index(float(row["R_accretion_shock"])) for row in (a,b)]
        for p in peaks:
            ok = p["accepted"]=="true"
            # Relate all estimates to the same known start. No surface
            # position is available for a rejected trial endpoint.
            shell = int(p["k"]) if p["family"] not in ("u","w") else None
            yield dict(step=int(s["step"]),attempt=int(p["check"]),accepted=int(ok),
                       family=p["family"],component=int(p["component"]),k=int(p["k"]),
                       shock_start=before,shock_end=after if ok else None,
                       shell_minus_shock_start=shell-before if shell else None,
                       dt_s=float(p["dt_s"]),estimate=float(p["value"]),gmres=accepted if ok else rejected)


if __name__=="__main__":
    save(Path(sys.argv[4]),interval(Path(sys.argv[1]),*map(int,sys.argv[2:4])))
