"""Provisional step counts for an explicitly paired, frozen IR replay.

Only complete the observation after the driver's final writes.csv row.
Neither the checkpoint nor any bytes of the trial directory are served.
"""
import csv
import math

from cloud_prefix import clock_after, file_digest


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
    return dict(step=end,time_s=clock[0],time_lo_s=clock[1],dt_s=dt,**work)
