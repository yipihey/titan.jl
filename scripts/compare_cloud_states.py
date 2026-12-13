"""Compare equal-time fixed-grid cloud checkpoints using h5dump, independent of Julia.

Usage: compare_cloud_states.py REFERENCE TRIAL > differences.csv
The two checkpoints must share initial and boundary data (check run provenance).
The first largest absolute change is reported with both signed values and a
one-based index. For individual E_g and F_g fields this denotes the shell
and face respectively. For aggregate matrices it is the flat h5dump position.
Identical fields have no change location. relative_sup is normalized by the
reference peak and is undefined when that peak is zero.
"""
import csv
import math
from pathlib import Path
import re
import subprocess
import sys

from force_window import frames_for_steps

FIELDS = ("r", "m", "rho", "T", "u", "w", "E", "F", "x_chem", "Y_nuc", "h2_pops")


def read(path):
    args = ["h5dump", "-y", "-m", "%.17g", "-a", "/config_toml", "-a", "/meta/time"]
    for name in FIELDS:
        args.extend(("-d", "/state/"+name))
    dump = subprocess.check_output([*args, path], text=True)
    # h5dump prints round-trip decimal doubles without array indices (-y).
    keys = re.findall(r'^(?:ATTRIBUTE|DATASET) "([^"]+)"', dump, re.M)
    shapes = re.findall(r"^   DATASPACE  SIMPLE \{ \( ([0-9, ]+) \)", dump, re.M)
    if keys != ["config_toml","time",*("/state/"+k for k in FIELDS)] or len(shapes)!=len(FIELDS):
        raise ValueError("Unexpected field order or shape")
    sections = re.findall(r"DATA \{\n(.*?)\n\s*\}", dump, re.S)
    if len(sections) != len(FIELDS)+2:
        raise ValueError("Unexpected checkpoint format")
    config, time = sections[:2]
    data = {}
    for name, shape, block in zip(FIELDS, shapes, sections[2:]):
        dims = tuple(map(int,shape.split(",")))
        values = list(map(float, block.split(",")))
        if len(values)!=math.prod(dims) or not values or not all(map(math.isfinite,values)):
            raise ValueError("Invalid "+name)
        data[name] = values
        if name in ("E", "F", "x_chem", "Y_nuc"):
            for col in range(dims[1]):
                data[f"{name}_{col+1}"] = values[col::dims[1]]
    return config, float(time), data


def checkpoint_frames(root, first, last):
    """Pair accepted records and profiles with the exact same checkpoint clock."""
    config = None
    for frame, step in frames_for_steps(root, first, last):
        saved, clock, state = read(root/"ck"/f"ck_{int(step['step']):09d}.h5")
        if clock != float(step["t_s"]) or config is not None and saved != config:
            raise ValueError("Mismatched clock or configuration")
        config = saved
        yield frame, step, state


def compare(ref, trial):
    cfg, time, a = read(ref)
    other, stop, b = read(trial)
    if cfg != other or time != stop or not math.isfinite(time) or a["r"] != b["r"]:
        raise ValueError("Different configuration, elapsed time or grid")
    if a.keys() != b.keys():
        raise ValueError("Different group or species counts")
    for name in a:
        x,y = a[name],b[name]
        if len(x) != len(y):
            raise ValueError("Different shapes for "+name)
        yield differences(time, name, x, y)


def differences(time, name, x, y):
    gap = [abs(i-j) for i,j in zip(x,y,strict=True)]
    peak = max(gap)
    where = gap.index(peak) if peak else None
    scale = max(map(abs,x))
    return dict(time_s=time, field=name, entries=len(x), changed=sum(d!=0 for d in gap),
                reference_max_abs=scale, max_abs=peak, relative_sup=peak/scale if scale else None,
                max_fractional=max(d/v for d,v in zip(gap,x)) if name in ("rho","T") else None,
                trial_max_abs=max(map(abs,y)),
                max_abs_index=where+1 if where is not None else None,
                reference_at_change=x[where] if where is not None else None,
                trial_at_change=y[where] if where is not None else None)


if __name__ == "__main__":
    writer = None
    for row in compare(*map(Path,sys.argv[1:])):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
