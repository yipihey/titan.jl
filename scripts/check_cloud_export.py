"""Check a contiguous full-cadence Eulerian cloud export against saved checkpoints.

Run with python3 scripts/check_cloud_export.py RUN FIRST LAST (inclusive).
Choose an already published range. Reads one published frame at a time.
"""
import argparse
import csv
import json
from pathlib import Path
from explorer.verify import check_cloud_frame, frame_columns

from compare_cloud_states import read


def window(path, first, last):
    with path.open() as stream:
        result = {}
        for row in csv.DictReader(stream):
            step = int(float(row["step"]))
            if step > last:
                break
            if step < first:
                continue
            if step in result:
                raise ValueError(f"Duplicate step {step} in {path}")
            result[step] = row
    if list(result) != list(range(first, last+1)):
        raise ValueError(f"Incomplete or unordered steps in {path}")
    return result


def check_perf(step, perf, solver, data):
    for p, s in (("dt_s","dt_s"), ("t_s","time_s"), ("time_lo_s","time_lo_s"),
                 ("newton_iters","newton"), ("err_est","error_estimate"),
                 ("rej_newton","rejected_newton"), ("rej_err","rejected_error")):
        if float(perf[p]) != float(solver[s]):
            raise ValueError(f"Step {step} disagrees on {p}")
    if perf["mode"] != solver["mode"]:
        raise ValueError(f"Step {step} disagrees on mode")
    # Julia prints these three fields to 4 or 8 significant figures.
    for name, value, digits in (("wall_s",float(solver["wall_s"]),4),
                                ("rho_c",data["rho"][0],8), ("T_c",data["T"][0],8)):
        if float(perf[name]) != float(format(value,f".{digits}g")):
            raise ValueError(f"Step {step} disagrees on {name}")


def check(root, first, last):
    if last < first:
        raise ValueError("Reversed step range")
    export = root/"export"
    index = json.loads((export/"frames.json").read_text())
    keys = index["scalars"]
    frames = [f for f in index["frames"] if first <= f["s"][keys.index("step")] <= last]
    fields = index["fields"]
    diag = window(root/"diagnostics.csv", first, last)
    if diag != window(export/"track.csv", first, last):
        raise ValueError("Track differs from diagnostic history")
    solver = window(root/"solver.csv", first, last)
    perf = window(export/"perf.csv", first, last)
    with (export/"frames.f32").open("rb") as stream:
        for step, frame in zip(diag,frames,strict=True):
            _, clock, data = read(root/"ck"/f"ck_{step:09d}.h5",precise=True)
            if clock != tuple(float(solver[step][k]) for k in ("time_s","time_lo_s")):
                raise ValueError(f"Checkpoint clock differs at step {step}")
            for key in ("step","time_s","time_lo_s","T_c","M_surface","R_surface","dt_s"):
                if float(diag[step][key]) != frame["s"][keys.index(key)]:
                    raise ValueError(f"Frame scalar {key} differs at step {step}")
            for key in ("time_s","time_lo_s","dt_s"):
                if float(diag[step][key]) != float(solver[step][key]):
                    raise ValueError(f"Solver and profile disagree on {key} at step {step}")
            if data["T"][0] != float(diag[step]["T_c"]):
                raise ValueError(f"Central temperature differs at step {step}")
            check_perf(step,perf[step],solver[step],data)
            stream.seek(frame["off"])
            raw = stream.read(4*len(fields)*frame["n"])
            check_cloud_frame(dict(zip(keys,frame["s"],strict=True)),
                              frame_columns(fields,frame["n"],raw),data,clock)
            yield step,clock,data,diag[step],solver[step]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("last",type=int)
    count = sum(1 for _ in check(**vars(parser.parse_args())))
    print(f"Verified {count} frames, histories and performance rows")
