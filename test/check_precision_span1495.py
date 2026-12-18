"""Compare one failed proposal, refined replays and a longer continuous interval."""
from math import fsum
from pathlib import Path
import subprocess
import sys

from check_precision_defect import (checkpoint, fluxes, peaks, profiles, read, records,
                                    reference_window, report, save, stamp, summary, trajectory)
from check_precision_newton import breakdown
from check_precision_storage import samples, storage_stats
from cloud_prefix import clock_after, pinned_provenance


def verify_retry(root, data, output):
    trace = data/"trace"
    subprocess.run(["h5diff", "-q", checkpoint(root, 1495), trace/"trial-1495.h5"], check=True)
    stages = list(breakdown(root, trace))
    save(output/"stages.csv", stages)
    # Each solve can try first with and then without IR. Select the
    # first proposal only, retaining both passing and failing checks.
    first = {}
    for row in records(trace/"closures.csv"):
        if row["phase"] == "trial":
            first.setdefault(int(row["call"]), row)
    begin = stages[0]["calls"]+1
    end = begin+stages[1]["calls"]
    assert stages[1]["stage"] == "full_BDF"
    rows = []
    for i in range(begin, end):
        r = first[i]
        gas = float(r["gas"])
        rows.append(dict(call=i, shell=r["k"], ratio=r["ratio"], passed=r["ok"],
                         gas=gas, E2_over_gas=float(r["E2"])/gas, LW_over_gas=float(r["E3"])/gas))
    save(output/"endpoint.csv", rows)
    report(root, data/"candidate", output/"retry", 1494, (1, 2, 4))


def cost(name, folder, steps):
    result = summary(name, steps)
    key = "newton" if folder is None else "accepted_newton"
    result["newton"] = sum(int(row[key]) for row in steps)
    result["max_error"] = max(float(row["error_estimate" if folder is None else "err_est"]) for row in steps)
    costs = list(records(folder/"cost.csv")) if folder is not None else []
    result["compile_s"] = fsum(float(c["compile_s"]) for c in costs) if costs else None
    result["allocated"] = sum(int(c["bytes"]) for c in costs) if costs else None
    result["peak_rss"] = max((int(c["peak_rss_bytes"]) for c in costs), default=None)
    return result


def subdivisions(clock,coarse,n):
    """Exactly subdivide every coarse interval, including the first one."""
    goals = []
    for row in coarse:
        for _ in range(n):
            clock = clock_after(clock,float(row["dt_s"])/n)
            goals.append(clock)
        assert clock == stamp(row,"time")
    return goals


def audit(data, output, start=1494, stop=1502, *, retry=True, refine=False):
    """Validate the managed, adaptive and matched trajectories at the same final clock."""
    assert start<stop and (not retry or (start,stop)==(1494,1502))
    root = data/"window"
    pin = root/"pin"
    pinned_provenance(root, pin/"prefix.sha256", range(start, stop+1))
    diag = list(records(pin/"diagnostics.csv"))
    assert [int(float(s["step"])) for s in diag] == list(range(start, stop+1))
    previous = diag[0]
    ref = reference_window(pin, start, stop, slice_clock=stamp(previous, "time"))
    cfg, _, initial = read(checkpoint(root, start), precise=True)
    output.mkdir()
    if retry:
        verify_retry(root, data, output)
    work = [cost("managed", None, ref)]
    gas = list(samples(root, root, data/"storage", ref, start=start, name="managed", managed=True))
    budgets = [dict(path="managed", **storage_stats(gas))]
    paths = {"managed": checkpoint(root, stop)}
    flux, fields, equal_times = {}, [], []
    methods = ["adaptive","matched"]
    if refine:
        methods.extend(("grid2","grid4"))
    for name in methods:
        directory = data/name
        targets = [stamp(s, "time") for s in ref]
        if name == "adaptive":
            targets = targets[-1:]
        elif name.startswith("grid"):
            targets = subdivisions(stamp(previous,"time"),coarse,int(name[4:]))
        steps, last = trajectory(root, directory, start, previous, ref, targets=targets)
        if name=="adaptive":
            coarse = steps
        elif name.startswith("grid"):
            # Extra steps would invalidate a comparison at this refinement ratio.
            assert len(steps)==len(targets) and all(stamp(r,"time")==t for r,t in zip(steps,targets,strict=True))
            if name=="grid2":
                subprocess.run(["h5diff","-q",last,directory/"restart"/last.name],check=True)
        # Both independent starts must reproduce the corresponding short
        # replays until the different time schedules can affect a step.
        if retry:
            p = 1 if name == "adaptive" else 2
            for k in range(start+1, start+p+1):
                file = f"trial-{k}.h5"
                subprocess.run(["h5diff", "-q", directory/file, data/"candidate"/str(p)/file], check=True)
        work.append(cost(name, directory, steps))
        storage = list(samples(root, directory, data/"storage", steps, start=start))
        budgets.append(dict(path=name, **storage_stats(storage)))
        gas.extend(storage)
        assert work[-1]["duration_s"] == work[0]["duration_s"]
        flux[name] = fluxes(initial, directory, steps)
        for label, path in paths.items():
            fields.extend(dict(left=label, right=name, **row) for row in profiles(path, last))
        paths[name] = last
        if name == "matched":
            for i, goal in enumerate(targets, start+1):
                step, = [s for s in steps if stamp(s, "time") == goal]
                file = directory/("trial-"+str(step["step"])+".h5")
                for row in profiles(checkpoint(root, i), file):
                    if row["field"] in ("T", "rho", "x_chem_2", "F_1", "u", "E_1"):
                        equal_times.append(dict(reference=i, trial=step["step"], **row))
    save(output/"work.csv", work)
    save(output/"storage.csv", gas)
    save(output/"storage_totals.csv", budgets)
    save(output/"profiles.csv", fields)
    save(output/"matched.csv", equal_times)
    save(output/"peak.csv", peaks(cfg, initial, flux, ("adaptive", "matched"), interior=False))
    if refine:
        save(output/"flux_refinement.csv",
             peaks(cfg,initial,flux,("adaptive","grid2","grid4"),interior=False))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    audit(*map(Path, sys.argv[1:]))
