"""Compare equal-time fixed-grid cloud checkpoints using h5dump, independent of Julia.

Usage: compare_cloud_states.py [--refine-time] REFERENCE TRIAL > differences.csv
The two checkpoints must share initial and boundary data (check run provenance).
With --refine-time only solver.dterr_rtol may change and must decrease.
The first largest absolute change is reported with both signed values and a
one-based index. For individual E_g and F_g fields this denotes the shell
and face respectively. For aggregate matrices it is the flat h5dump position.
Identical fields have no change location. relative_sup is normalized by the
reference peak and is undefined when that peak is zero.
"""
import argparse
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tomllib

from force_window import frames_for_steps

FIELDS = ("r", "m", "rho", "T", "u", "w", "E", "F", "x_chem", "Y_nuc", "h2_pops")


def read(path, *, include_h2=True):
    """Require populations unless the caller identifies an analytic run."""
    fields = FIELDS if include_h2 else tuple(k for k in FIELDS if k != "h2_pops")
    args = ["h5dump", "-y", "-m", "%.17g", "-a", "/config_toml", "-a", "/meta/time"]
    for name in fields:
        args.extend(("-d", "/state/"+name))
    dump = subprocess.check_output([*args, path], text=True)
    # h5dump prints round-trip decimal doubles without array indices (-y).
    keys = re.findall(r'^(?:ATTRIBUTE|DATASET) "([^"]+)"', dump, re.M)
    shapes = re.findall(r"^   DATASPACE  SIMPLE \{ \( ([0-9, ]+) \)", dump, re.M)
    if keys != ["config_toml","time",*("/state/"+k for k in fields)] or len(shapes)!=len(fields):
        raise ValueError("Unexpected field order or shape")
    sections = re.findall(r"DATA \{\n(.*?)\n\s*\}", dump, re.S)
    if len(sections) != len(fields)+2:
        raise ValueError("Unexpected checkpoint format")
    config, time = sections[:2]
    data = {}
    for name, shape, block in zip(fields, shapes, sections[2:]):
        dims = tuple(map(int,shape.split(",")))
        values = list(map(float, block.split(",")))
        if len(values)!=math.prod(dims) or not values or not all(map(math.isfinite,values)):
            raise ValueError("Invalid "+name)
        data[name] = values
        if name in ("E", "F", "x_chem", "Y_nuc"):
            for col in range(dims[1]):
                data[f"{name}_{col+1}"] = values[col::dims[1]]
    return config, float(time), data


def shell_volume(a, b):
    """Spherical shell in cm³ from checkpoint radii, factored for thin cells."""
    if not 0 <= a < b < math.inf:
        raise ValueError("Invalid shell radii")
    return (4*math.pi/3)*(b-a)*(b*b+b*a+a*a)


def checkpoint_frames(root, first, last):
    """Pair accepted records and profiles with the exact same checkpoint clock."""
    config = None
    for frame, step in frames_for_steps(root, first, last):
        saved, clock, state = read(root/"ck"/f"ck_{int(step['step']):09d}.h5")
        if clock != float(step["t_s"]) or config is not None and saved != config:
            raise ValueError("Mismatched clock or configuration")
        config = saved
        yield frame, step, state


def check_time_refinement(base, trial):
    """Require a stricter time error control with every other setting fixed."""
    def split(config):
        solver = config["solver"].copy()
        tol = solver.pop("dterr_rtol")
        if type(tol) not in (int, float) or not math.isfinite(tol):
            raise ValueError("Invalid time tolerance")
        return tol, dict(config, solver=solver)

    r, a = split(base)
    s, b = split(trial)
    if not 0 < s < r or a != b:
        raise ValueError("Only solver.dterr_rtol may change and it must decrease")


def checkpoint_config(block):
    # h5dump encloses the multiline attribute in one pair of double quotes.
    raw = block.strip()
    if not raw.startswith('"') or not raw.endswith('"'):
        raise ValueError("Expected a quoted configuration")
    return tomllib.loads(raw[1:-1])


def compare(ref, trial, *, refine_time=False):
    cfg, time, a = read(ref)
    other, stop, b = read(trial)
    if refine_time:
        check_time_refinement(checkpoint_config(cfg), checkpoint_config(other))
    elif cfg != other:
        raise ValueError("Different configuration")
    if time != stop or not math.isfinite(time) or a["r"] != b["r"]:
        raise ValueError("Different elapsed time or grid")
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine-time", action="store_true")
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    args = parser.parse_args()
    writer = None
    for row in compare(args.reference, args.trial, refine_time=args.refine_time):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
