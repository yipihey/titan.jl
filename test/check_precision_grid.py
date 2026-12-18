"""Check continuation and convergence over the first five accepted steps of Run 99."""
from math import fsum, log2
from pathlib import Path
import sys

from check_compensated_exchange import check_control
from check_growth_window import trajectory
from check_thermal_grid import profiles
from cloud_prefix import clock_after, pinned_provenance
from cloud_spectrum import check
from compare_projection_window import records, reference_window, save, summary
from refinement_cost import stamp, remaining

START, STOP = 1059, 1064


def report(root, data, out):
    pin = root/"pin"
    pinned_provenance(root,pin/"prefix.sha256",range(START,STOP+1))
    first = next(iter(records(pin/"diagnostics.csv")))
    initial = stamp(first,"time")
    original = reference_window(pin,START,STOP,slice_clock=initial)
    controls = [stamp(s,"time") for s in original]
    work, changes, orders, states = [], [], [], {}
    for p in (1,2,4):
        folder = data/f"grid{p}"
        goals = []
        t = initial
        for s in original:
            for _ in range(p):
                t = clock_after(t,float(s["dt_s"])/p)
                goals.append(t)
            check(t==stamp(s,"time"),"Lost reference clock")
        steps, _ = trajectory(root,folder,START,first,original,targets=goals)
        if p==1:
            check_control(root,folder,steps,original)
        # Targets cap proposals. The controller can take several steps
        # to reach one target, so use the verified time, never a file index.
        by_time = {stamp(r,"time"):r for r in steps}
        check(all(t in by_time for t in goals),"Missing refinement target")
        costs = list(records(folder/"cost.csv"))
        work.append(dict(summary(p,steps),rss_bytes=max(int(r["peak_rss_bytes"]) for r in costs),
                         compile_s=fsum(float(r["compile_s"]) for r in costs)))
        for k,t in enumerate(controls,1):
            states[p,k] = folder/f"trial-{by_time[t]['step']}.h5"
            if p>1:
                for row in profiles(states[p//2,k],states[p,k]):
                    changes.append(dict(coarse=p//2,fine=p,reference_step=START+k,elapsed_s=remaining(initial,t),**row))
    for key in ("rho","T","x_chem_2","E_1","E_2","E_3","F_1","ir_history","u"):
        for mode in ("end","peak"):
            pairs = []
            for p in (1,2):
                eligible = [s for s in changes if s["field"]==key and s["coarse"]==p
                            and (mode=="peak" or s["reference_step"]==STOP)]
                pairs.append(max(eligible,key=lambda s:s["max_abs"]))
            a,b = pairs
            orders.append(dict(field=key,summary=mode,coarse_abs=a["max_abs"],fine_abs=b["max_abs"],
                               coarse_step=a["reference_step"],fine_step=b["reference_step"],
                               fine_index=b["max_abs_index"],fine_relative_sup=b["relative_sup"],
                               log2_ratio=log2(a["max_abs"]/b["max_abs"]) if min(a["max_abs"],b["max_abs"])>0 else None))
    out.mkdir()
    save(out/"grids.csv",work)
    save(out/"changes.csv",changes)
    save(out/"orders.csv",orders)


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
