"""Compare equal-time fixed-grid cloud checkpoints using h5dump, independent of Julia.

Usage: compare_cloud_states.py REFERENCE TRIAL > differences.csv
The two checkpoints must share initial and boundary data (check run provenance).
"""
import csv
import math
from pathlib import Path
import re
import subprocess
import sys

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
        gap = [abs(i-j) for i,j in zip(x,y)]
        scale = max(map(abs,x))
        yield dict(time_s=time,field=name,entries=len(x),changed=sum(d!=0 for d in gap),
                   reference_max_abs=scale,max_abs=max(gap),
                   relative_sup=max(gap)/scale if scale else None,
                   max_fractional=max(d/v for d,v in zip(gap,x)) if name in ("rho","T") else None)


if __name__ == "__main__":
    writer = None
    for row in compare(*map(Path,sys.argv[1:])):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
