"""Provisional step counts for an explicitly paired, frozen IR replay.

Only complete the observation after the driver's final writes.csv row.
Neither the checkpoint nor any bytes of the trial directory are served.
"""
import csv
import math

from cloud_prefix import clock_after, file_digest

# SHA-256 of scripts/cloud_stream_observe.jl at 103de192. These are archived
# IR observations. The analysis checkout need not contain the old driver.
RECORDER_SHA256 = "0d024e6a6cd2c97c522b3c4c38beb711c429c11b4c0014d9f17aeb5e67bfdab6"
STAGES = ("midpoint","endpoint")
FIELDS = ("solves","newton","gmres","relative","thermal")


def stage_values(step, pair, *, angular=None):
    """Verify both retained H₂ stages against one accepted step.

    Recorded measurements carry the angular digest and counts outside
    the retained stages. Historical replays require all Newton work in
    the accepted attempt to belong to the two supplied stages.
    """
    values = []
    for r,stage in zip(pair,STAGES,strict=True):
        if r["step"]!=step["step"] or r["stage"]!=stage:
            raise ValueError("Mismatched H₂ stage")
        work = [int(r[k]) for k in FIELDS[:3]]
        errors = [float(r[k]) for k in FIELDS[3:]]
        if work[0]<1 or min(work)<0 or any(not 0<=v<math.inf for v in errors):
            raise ValueError("Invalid stage record")
        values.extend(work+errors)
    if max(float(r[k]) for r in pair for k in FIELDS[3:])!=float(step["balance"]):
        raise ValueError("Inconsistent stage closure")
    if angular is not None:
        if any(r["recorder"]!=RECORDER_SHA256 or r["angular"]!=angular or
               any(r[k]!=step[k] for k in ("time","time_lo","dt")) for r in pair):
            raise ValueError("Wrong recorder, clock or angular state")
    for field,total in (("newton","niters"),("gmres","gmres")):
        other = int(step[total])-sum(int(r[field]) for r in pair)
        if other<0 or (angular is None and field=="newton" and other) or (
                angular is not None and any(int(r["other_"+field])!=other for r in pair)):
            raise ValueError("Inconsistent stage totals")
    return values


def regular(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("Missing or linked stream file")
    return path


def complete_rows(root, name):
    path = root/name
    if not path.exists() and not path.is_symlink():
        return []
    with regular(path).open(newline="") as f:
        return list(csv.DictReader(line for line in f if line.endswith("\n")))


def latest(root, base):
    if not root.is_symlink() and not root.exists():
        return None
    if root.is_symlink() or root.resolve(strict=True)!=root:
        raise ValueError("Changed stream location")
    commits = complete_rows(root,"writes.csv")
    if not commits:
        return None
    steps = complete_rows(root,"steps.csv")
    restarts = complete_rows(root,"restart.csv")
    end = int(base["step"])
    clock = (base["time_s"],base["time_lo_s"])
    if len(commits)>min(len(steps),len(restarts)):
        raise ValueError("Incomplete step history")
    for entry, step, restart in zip(commits,steps,restarts):
        end += 1
        if any(int(r["step"])!=end for r in (entry,step,restart)):
            raise ValueError("Different step sequences")
        dt = float(step["dt"])
        nxt = (float(step["time"]),float(step["time_lo"]))
        if (not 0<dt<math.inf or not all(map(math.isfinite,nxt)) or
                not clock<nxt or clock_after(clock,dt)!=nxt):
            raise ValueError("Discontinuous streaming clock")
        clock = nxt
    bundle = root/f"checkpoint-{end}"
    if bundle.is_symlink():
        raise ValueError("Linked checkpoint")
    data = regular(bundle/"stream.h5")
    if (data.stat().st_size!=int(restart["bytes"]) or
            file_digest(data)!=regular(bundle/"sha256").read_text().strip()):
        raise ValueError("Unpublished or changed checkpoint")
    work = dict(newton=int(step["niters"]),gmres=int(step["gmres"]),
                newton_retries=int(restart["newton_rejections"]),
                error_retries=int(restart["error_rejections"]))
    if min(work.values())<0:
        raise ValueError("Invalid work counts")
    stages = root/"stages.csv"
    if stages.exists() or stages.is_symlink():
        # A writer may already have started the next step. Only read
        # the pair belonging to the last complete checkpoint write.
        stop = 2*len(commits)
        pair = complete_rows(root,"stages.csv")[stop-2:stop]
        stage_values(step,pair,angular=restart["angular"])
        work["stages"] = {r["stage"]:dict(newton=int(r["newton"]),gmres=int(r["gmres"]))
                          for r in pair}
        work["outside_gmres"] = int(pair[0]["other_gmres"])
    if "err_est" in step:
        estimate = float(step["err_est"])
        if not 0<=estimate<math.inf:
            raise ValueError("Invalid time error")
        work["error_estimate"] = estimate
    return dict(step=end,time_s=clock[0],time_lo_s=clock[1],dt_s=dt,**work)
