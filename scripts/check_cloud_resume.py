"""Verify a managed coupled cloud branch against a split restart of that branch.

Both runs must retain every checkpoint, snapshot and per-step ledger. Compare
the solver's two-part clock, stored HDF5 datasets and explorer exports. A cold
H₂ cache may turn a hit into a transfer on the first step after resume.
"""
import argparse
import csv
import json
from math import isfinite
from pathlib import Path
import subprocess
import tomllib

from cloud_prefix import collect, file_digest, performance_clock
from explorer_profiles import frame_size


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def history(root, actions):
    require(not (root/".writer").exists() and not (root/"failure.json").exists(), "Incomplete run")
    info = json.loads((root/"provenance.json").read_text())
    latest = tomllib.loads((root/"latest.toml").read_text())
    status = tomllib.loads((root/"status.toml").read_text())
    events = [json.loads(line) for line in (root/"events.jsonl").read_text().splitlines()]
    require([e["args"][0] for e in events] == actions and info["args"] == events[0]["args"]
            and all(e["git"] == info["git"] for e in events), "Unexpected branch or resume history")
    start = info["parent"]["step"]
    stop = latest["step"]
    require(file_digest(root/"parent"/"ck"/f"ck_{start:09d}.h5") == info["parent"]["sha256"],
            "Parent checkpoint changed")
    require(status["state"] == "step_budget" and status["step"] == status["snapshot_step"] == stop
            and latest["file"] == f"ck_{stop:09d}.h5", "Wrong final step")
    ends = []
    n = start
    for e in events:
        args = e["args"]
        n += int(args[args.index("--steps")+1])
        ends.append(n)
    require(n == stop and start < ends[0], "Unexpected step counts")
    for key in ("config","boundary"):
        require(file_digest(root/(key+".toml")) == latest[key], "Changed "+key)
    # Check all checkpoint times and the most recent digest, plus step,
    # stage and retry ordering. Reject any trailing uncommitted CSV lines.
    ledgers = set()
    for name, data in collect(root, stop, start=start).items():
        if name.endswith(".csv"):
            require(data == (root/name).read_bytes(), "Trailing records in "+name)
            ledgers.add(name)
    export = root/"export"
    meta = json.loads((export/"frames.json").read_text())
    require(frame_size(meta) == (export/"frames.f32").stat().st_size, "Truncated explorer history")
    for frame, row in zip(meta["frames"], table(root/"diagnostics.csv"), strict=True):
        values = dict(zip(meta["scalars"], frame["s"], strict=True))
        for key in ("step","time_s","time_lo_s","dt_s","T_c","M_surface","L_nuc"):
            expected = float(row[key])
            require(values[key] == (expected if isfinite(expected) else None), "Changed explorer scalar "+key)
    return info, latest["runtime"], [start, *ends], ledgers


def compare_ledgers(full, split, original, resumed):
    """Include every validated ledger, even ones introduced after the first runs."""
    require(original == resumed, "Different ledgers "+str(sorted(original ^ resumed)))
    required = {"solver.csv", "conservation.csv", "diagnostics.csv", "h2_stages.csv",
                "radiation_budget.csv", "radiation_midpoints.csv"}
    require(required <= original, "Missing ledgers "+str(sorted(required - original)))
    # Only solver.csv has timing and cold-cache exceptions, checked row by row below.
    for name in sorted(original - {"solver.csv"}):
        require(file_digest(full/name) == file_digest(split/name), "Different "+name)


def compare_checkpoint(left, right):
    # h5diff alone can succeed on just the common objects. Check the
    # full schema (apart from the filename line) before the values.
    headers = [subprocess.check_output(["h5dump","-H",path]).split(b"\n",1)[1]
               for path in (left,right)]
    require(headers[0] == headers[1], f"Checkpoint schema changed in {right}")
    subprocess.run(["h5diff","-q",left,right],check=True)


def verify(full, split):
    a, runtime, (start, stop), original = history(full, ["branch"])
    b, other, (initial, cut, final), resumed_ledgers = history(split, ["branch","resume"])
    require((start,stop) == (initial,final) and start < cut < stop, "Different restart interval")
    require(runtime == other, "Different Julia runtimes")
    for key in ("parent", "parent_provenance_sha256", "git", "files", "patch_sha256", "threads", "julia"):
        require(a[key] == b[key], "Different provenance "+key)
    compare_ledgers(full, split, original, resumed_ledgers)
    for name in ("config.toml","boundary.toml","Manifest.toml","changes.patch",
                 "export/frames.json","export/frames.f32","export/track.csv"):
        require(file_digest(full/name) == file_digest(split/name), "Different "+name)
    for step in range(start,stop+1):
        name = f"ck/ck_{step:09d}.h5"
        compare_checkpoint(full/name,split/name)
    for step, left, right, perf, resumed in zip(range(start+1,stop+1),
            table(full/"solver.csv"),table(split/"solver.csv"),
            table(full/"export/perf.csv"),table(split/"export/perf.csv"),strict=True):
        for row in (left,right,perf,resumed):
            row.pop("wall_s")
        require(perf == resumed and int(perf["step"]) == step and perf["mode"] == left["mode"]
                and perf["newton_iters"] == left["newton"] and perf["rej_newton"] == left["rejected_newton"]
                and perf["rej_err"] == left["rejected_error"]
                and float(perf["err_est"]) == float(left["error_estimate"])
                and float(perf["dt_s"]) == float(left["dt_s"])
                and performance_clock(perf) == (float(left["time_s"]),float(left["time_lo_s"])),
                f"Different explorer work at {step}")
        cold = int(right["h2_transfers"])-int(left["h2_transfers"])
        if step == cut+1:
            require(cold in (0,1) and cold == int(left["h2_reuses"])-int(right["h2_reuses"]),
                    "Changed H₂ requests after restart")
            for row in (left,right):
                row.pop("h2_transfers")
                row.pop("h2_reuses")
        require(left == right, f"Different numerical work at {step}")
        yield step, left["dt_s"], left["newton"], left["gmres"], cold


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("full", type=Path)
    parser.add_argument("split", type=Path)
    args = parser.parse_args()
    rows = list(verify(args.full, args.split))
    print("step,dt_s,newton,gmres,extra_transfers")
    for row in rows:
        print(*row, sep=",")
