"""Check physical intervals and controller counts in refine_cloud_step.jl output.

python3 -B scripts/refinement_cost.py [--allow-be] [--window-s SECONDS [--exact-window]] [--trial-reference PATH] RUN REFINEMENT_DIR > cost.csv
"""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from cloud_prefix import attributes, clock, clock_after, file_digest, time_sum


def counts(path):
    return tuple(map(int,attributes(path,"/controller/n_accept",
                                    "/controller/n_reject_newton","/controller/n_reject_err")))


def stamp(row,key):
    return float(row[key+"_s"]),float(row.get(key+"_lo_s",0.))


def remaining(start,target):
    delta,error = time_sum(target[0],-start[0])
    return delta+(error+(target[1]-start[1]))


def advanced(start,dt,*,precise,landing=None):
    if not 0 < dt < math.inf:
        raise ValueError("Invalid substep duration")
    if not precise:
        return start[0]+dt,0.
    hi,lo = clock_after(start,dt)
    # Only an explicit one-part output time permits rounding the final
    # duration. A free step must preserve even a sub-tick clock offset.
    if (landing is not None and (hi,0.)==landing and dt==remaining(start,landing)
            and abs(lo)<=math.ulp(dt)/2):
        return landing
    return hi,lo


def interval(rows, start, end, n, *, tails=None, free_dt=None, allow_be=False):
    """A bin can require several accepted steps, but must land exactly on its target."""
    precise = tails is not None
    lo,tail = tails if precise else (0.,0.)
    initial,final = (start,lo),(end,tail)
    t, i = initial, 1
    for row in rows:
        if i==n:
            target = final
        elif free_dt is not None:
            target = clock_after(initial,free_dt*(i/n))
        else:
            target = start+(end-start)*(i/n),0.
        stop = stamp(row,"time")
        expected = advanced(t,float(row["dt_used"]),precise=precise,
                            landing=target if free_dt is None else None)
        if (int(row["bin"])!=i or stamp(row,"from")!=t or stamp(row,"target")!=target
                or expected!=stop or not t < stop <= target
                or not (row["mode"]=="trbdf2" or allow_be and row["mode"] in ("be","be_fallback"))):
            raise ValueError("Mismatched refinement target, clock or integrator")
        t = stop
        if t == target:
            i += 1
    if t != final or i != n+1:
        raise ValueError("Missing accepted substep")


def requested_target(root, end):
    """Only count an archived output cap at a documented launch target."""
    args = json.loads((root/"provenance.json").read_text())["args"]
    targets = [args[i+1] for i,v in enumerate(args[:-1]) if v=="--until"]
    targets.extend(v.split("=",1)[1] for v in args if v.startswith("--until="))
    if len(targets)!=1 or float(targets[0])!=end:
        raise ValueError("Reference cap differs from the recorded output target")
    return end


def check_proposals(rows, initial, final, rejected, limits, *, reference_target=None,free=False,
                    external_cap=math.inf, capped_trial=False):
    """Check the controller chain, including the last-tick split in target_cap."""
    if capped_trial and (not free or reference_target is not None):
        raise ValueError("Trial caps require a free two-part reference interval")
    proposal = initial
    rn = re = splits = 0
    for row in rows:
        dt = float(row["dt_used"])
        start, target = float(row["from_s"]), float(row["target_s"])
        cap = float(row["cap_s"])
        if not 0 < proposal < math.inf or float(row["proposal_s"]) != proposal:
            raise ValueError("Broken timestep proposal chain")
        precise = "time_lo_s" in row
        if capped_trial and not all(key in row for key in ("from_lo_s","time_lo_s","target_lo_s")):
            raise ValueError("Trial cap missing a clock component")
        expected = remaining(stamp(row,"from"),stamp(row,"target")) if precise else target-start
        if int(row["bins"]) == 1 and not capped_trial:
            if reference_target is None:
                expected = math.inf
            elif reference_target != target:
                raise ValueError("Reference step has the wrong target")
        elif precise and free:
            # A slightly shorter proposal may strand an interval that
            # the solver cannot legally advance, even if the cap fits.
            available = min(proposal,external_cap)
            proposed = clock_after(stamp(row,"from"),min(available,expected))
            goal = stamp(row,"target")
            if proposed != goal and (available >= expected or clock_after(proposed,limits["dt_min"]) > goal):
                expected /= 2
                if not limits["dt_min"] <= expected <= available:
                    raise ValueError("Two-part target cannot be split above dt_min")
                splits += 1
            expected = min(expected,external_cap)
        endpoint = start + min(proposal,expected)
        midpoint = start + (target-start)/2
        if (not precise and math.isfinite(expected) and start < endpoint < target and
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


def check_reference(row, saved, ledger):
    """Independently compare the single-bin solve with both published ledgers."""
    if row["mode"]!=saved["mode"]:
        raise ValueError("Different reference integrator")
    for key,source in (("niters","newton"),("gmres","gmres"),
                       ("rejected_newton","rejected_newton"),("rejected_error","rejected_error")):
        if int(row[key])!=int(saved[source]):
            raise ValueError("Different reference "+key)
    for key in ("escaped_erg","imbalance","flux_work","src_net","dE_tot"):
        value = float(row[key])
        source = "h2_escaped_erg" if key=="escaped_erg" else key
        if not math.isfinite(value) or value!=float(ledger[source]):
            raise ValueError("Different reference "+key)


def cost(root, out, *, window_s=None, trial_reference=None, allow_be=False, exact_window=False):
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
    precise = "time_lo_s" in results[0]
    keys = {"from_lo_s","time_lo_s","target_lo_s"}
    if keys.intersection(steps[0]) != (keys if precise else set()):
        raise ValueError("Inconsistent substep clock columns")
    with (root/"solver.csv").open() as stream:
        if ("time_lo_s" in next(csv.reader(stream))) != precise:
            raise ValueError("Different solver and refinement clock formats")
    def checkpoint(path):
        return clock(path,precise=True) if precise else (*clock(path),0.)
    a, start, _, lo = checkpoint(prior)
    b, end, duration, tail = checkpoint(original)
    if (a,b)!=(k-1,k) or not (start,lo) < (end,tail) or results[0]["bins"]!="1":
        raise ValueError("Invalid reference interval")
    free_dt = None
    if exact_window:
        if not precise or window_s is None:
            raise ValueError("An exact window needs a duration and a two-part clock")
        goal = clock_after((start,lo),window_s)
        if not (start,lo) < goal < (end,tail):
            raise ValueError("Window must end strictly inside the step")
        end,tail = goal
        free_dt = window_s
    else:
        end = interval_end(start,end,window_s)
        if window_s is not None:
            tail = 0.
    if window_s is not None:
        reference, = cost(root,out/"reference",trial_reference=trial_reference,allow_be=allow_be)
        if reference["step"] != k:
            raise ValueError("Window belongs to a different step")
    elif precise and float(steps[0]["cap_s"])==math.inf:
        free_dt = duration
        if clock_after((start,lo),duration)!=(end,tail):
            raise ValueError("Free step differs from archived clock")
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
                int(row["step"])!=k or stamp(row,"time")!=(end,tail) or
                (n==1 and (accepted!=1 or (window_s is None and counts(trial)!=counts(original))))):
            raise ValueError("Inconsistent step counts or endpoint")
        sub = steps[offset:offset+accepted]
        if any(int(s["step"])!=k or int(s["bins"])!=n for s in sub):
            raise ValueError("Wrong step or subdivision")
        interval(sub,start,end,n,tails=(lo,tail) if precise else None,free_dt=free_dt,allow_be=allow_be)
        if checkpoint(trial)!=(a+accepted,end,float(sub[-1]["dt_used"]),tail):
            raise ValueError("Inconsistent checkpoint clock")
        extra = {}
        if allow_be:
            for mode in ("trbdf2","be_fallback","be"):
                extra[mode] = sum(s["mode"]==mode for s in sub)
            if n==1 and trial_reference is None and window_s is None:
                subprocess.run(["h5diff","-q",original,trial],check=True)
                with (root/"solver.csv").open() as stream:
                    saved = next(r for r in csv.DictReader(stream) if int(r["step"])==k)
                with (root/"conservation.csv").open() as stream:
                    ledger = next(r for r in csv.DictReader(stream) if int(r["step"])==k)
                check_reference(sub[0],saved,ledger)
        if detail.issubset(steps[0]):
            final = float(attributes(trial,"/meta/dt_next")[0])
            reference = None
            if n == 1:
                if window_s is not None:
                    reference = end
                elif math.isfinite(float(sub[0]["cap_s"])):
                    reference = requested_target(root,end)
            extra["last_tick_splits"] = check_proposals(sub,initial,final,(rn,re),limits,
                                                       reference_target=reference,free=free_dt is not None)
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
    parser.add_argument("--exact-window",action="store_true")
    parser.add_argument("--trial-reference",type=Path)
    parser.add_argument("--allow-be",action="store_true")
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    data = list(cost(**vars(args)))
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
