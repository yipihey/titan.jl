"""Check physical intervals and controller counts in refine_cloud_step.jl output.

python3 -B scripts/refinement_cost.py [--window-s SECONDS] [--trial-reference PATH] RUN REFINEMENT_DIR > cost.csv
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from cloud_prefix import attributes, clock, file_digest


def counts(path):
    return tuple(map(int,attributes(path,"/controller/n_accept",
                                    "/controller/n_reject_newton","/controller/n_reject_err")))


def interval(rows, start, end, n):
    """A bin can require several accepted steps, but must land exactly on its target."""
    t, i = start, 1
    for row in rows:
        target = end if i==n else start+(end-start)*(i/n)
        stop = float(row["time_s"])
        if (int(row["bin"])!=i or float(row["from_s"])!=t or float(row["target_s"])!=target
                or t+float(row["dt_used"])!=stop or not t < stop <= target
                or row["mode"]!="trbdf2"):
            raise ValueError("Mismatched refinement target, clock or integrator")
        t = stop
        if t == target:
            i += 1
    if t != end or i != n+1:
        raise ValueError("Missing accepted substep")


def requested_target(root, end):
    """Only count an archived output cap at a documented launch target."""
    args = json.loads((root/"provenance.json").read_text())["args"]
    targets = [args[i+1] for i,v in enumerate(args[:-1]) if v=="--until"]
    targets.extend(v.split("=",1)[1] for v in args if v.startswith("--until="))
    if len(targets)!=1 or float(targets[0])!=end:
        raise ValueError("Reference cap differs from the recorded output target")
    return end


def check_proposals(rows, initial, final, rejected, limits, *, reference_target=None):
    """Check the controller chain, including the last-tick split in target_cap."""
    proposal = initial
    rn = re = splits = 0
    for row in rows:
        dt = float(row["dt_used"])
        start, target = float(row["from_s"]), float(row["target_s"])
        cap = float(row["cap_s"])
        if not 0 < proposal < math.inf or float(row["proposal_s"]) != proposal:
            raise ValueError("Broken timestep proposal chain")
        expected = target-start
        if int(row["bins"]) == 1:
            if reference_target is None:
                expected = math.inf
            elif reference_target != target:
                raise ValueError("Reference step has the wrong target")
        endpoint = start + min(proposal,expected)
        midpoint = start + (target-start)/2
        if (math.isfinite(expected) and start < endpoint < target and
                math.nextafter(endpoint,math.inf) == target and
                limits["dt_min"] <= midpoint-start <= min(proposal,expected) and
                target-midpoint >= limits["dt_min"]):
            expected = midpoint-start
            splits += 1
        if cap != expected:
            raise ValueError("Unexplained timestep cap")
        nr, er = int(row["rejected_newton"]), int(row["rejected_error"])
        if (min(nr,er)<0 or not limits["dt_min"]<=dt<=min(cap,limits["dt_max"],
                max(proposal,limits["dt_min"]))):
            raise ValueError("Inconsistent retries or accepted timestep")
        rn += nr
        re += er
        proposal = float(row["next_s"])
    if not 0 < final < math.inf or proposal!=final or (rn,re)!=rejected:
        raise ValueError("Proposals or rejections differ from checkpoint")
    return splits


def interval_end(start, archived, window_s):
    if window_s is None:
        return archived
    stop = start + window_s
    if not start < stop < archived:
        raise ValueError("Window must end strictly inside the step")
    return stop


def cost(root, out, *, window_s=None, trial_reference=None):
    with (out/"resolution.csv").open() as f:
        results = list(csv.DictReader(f))
    with (out/"substeps.csv").open() as f:
        steps = list(csv.DictReader(f))
    if not steps or not results:
        raise ValueError("Missing refinement data")
    k = int(results[0]["step"])
    prior = root/"ck"/f"ck_{k-1:09d}.h5"
    original = root/"ck"/f"ck_{k:09d}.h5"
    # Never compare a solver experiment to an archived endpoint implicitly.
    manifest = out/"trial.csv"
    if manifest.exists() != (trial_reference is not None):
        raise ValueError("Trial replay requires its explicit trial reference and manifest")
    if trial_reference is not None:
        original = trial_reference
        with manifest.open() as stream:
            record, = csv.DictReader(stream)
        if record != dict(step=str(k), initial_sha256=file_digest(prior),
                          trial_sha256=file_digest(original)):
            raise ValueError("Mismatched trial replay input")
        if window_s is None:
            subprocess.run(["h5diff","-q",original,out/"bins-1.h5"],check=True)
    a, start, _ = clock(prior)
    b, end, _ = clock(original)
    if (a,b)!=(k-1,k) or not start < end or results[0]["bins"]!="1":
        raise ValueError("Invalid reference interval")
    end = interval_end(start,end,window_s)
    if window_s is not None:
        reference, = cost(root,out/"reference",trial_reference=trial_reference)
        if reference["step"] != k:
            raise ValueError("Window belongs to a different step")
    prev = counts(prior)
    detail = {"proposal_s","next_s","cap_s","rejected_error","rejected_newton"}
    if detail.intersection(steps[0]) and not detail.issubset(steps[0]):
        raise ValueError("Partial controller record")
    if detail.issubset(steps[0]):
        limits = tomllib.loads((root/"config.toml").read_text())["solver"]
        initial = float(attributes(prior,"/meta/dt_next")[0])
    offset = last = 0
    for row in results:
        n = int(row["bins"])
        trial = out/f"bins-{n}.h5"
        accepted, rn, re = (x-y for x,y in zip(counts(trial),prev))
        if (n<=last or min(rn,re)<0 or accepted!=int(row["accepted"]) or accepted<n or
                int(row["step"])!=k or float(row["time_s"])!=end or
                (n==1 and (accepted!=1 or (window_s is None and counts(trial)!=counts(original))))):
            raise ValueError("Inconsistent step counts or endpoint")
        sub = steps[offset:offset+accepted]
        if any(int(s["step"])!=k or int(s["bins"])!=n for s in sub):
            raise ValueError("Wrong step or subdivision")
        interval(sub,start,end,n)
        if clock(trial)!=(a+accepted,end,float(sub[-1]["dt_used"])):
            raise ValueError("Inconsistent checkpoint clock")
        extra = {}
        if detail.issubset(steps[0]):
            final = float(attributes(trial,"/meta/dt_next")[0])
            reference = None
            if n == 1:
                if window_s is not None:
                    reference = end
                elif math.isfinite(float(sub[0]["cap_s"])):
                    reference = requested_target(root,end)
            extra["last_tick_splits"] = check_proposals(sub,initial,final,(rn,re),limits,
                                                       reference_target=reference)
        yield dict(step=k,bins=n,accepted=accepted,rejected_newton=rn,rejected_error=re,
                   gmres=sum(int(s["gmres"]) for s in sub),
                   min_dt_s=min(float(s["dt_used"]) for s in sub),
                   max_dt_s=max(float(s["dt_used"]) for s in sub),
                   wall_s=math.fsum(float(s["wall_s"]) for s in sub),
                   allocated_bytes=sum(int(s["allocated_bytes"]) for s in sub),**extra)
        last, offset = n, offset+accepted
    if offset!=len(steps):
        raise ValueError("Unreported substeps")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--window-s",type=float)
    parser.add_argument("--trial-reference",type=Path)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    data = list(cost(args.root,args.out,window_s=args.window_s,trial_reference=args.trial_reference))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
