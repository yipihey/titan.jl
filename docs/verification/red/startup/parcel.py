"""Read the sparse compact profiles and the continuous red parent/child pair."""
import csv
import json
import math
from pathlib import Path
import struct
import sys

from compare import END

# 54c5d2d maps raw Gamma_1=0.8 to 0.8+sqrt(1e-8)/2. Compare after
# rounding this exact crossover to the same precision as the exports.
CROSS = struct.unpack("<f", struct.pack("<f", 0.8 + 0.5*math.sqrt(1e-8)))[0]


def profiles(folder):
    meta = json.loads((folder / "frames.json").read_bytes())
    names = [key for key, _ in meta["fields"]]
    col = names.index("cv_gam1")
    with (folder / "frames.f32").open("rb") as file:
        for frame in meta["frames"]:
            step, age = (frame["s"][meta["scalars"].index(k)] for k in ("step", "t_yr"))
            if age > END:
                break
            count = frame["n"]
            file.seek(frame["off"] + col * count * 4)
            values = struct.unpack(f"<{count}f", file.read(4*count))
            if not all(map(math.isfinite, values)):
                raise ValueError(f"Missing parcel response at {step}")
            yield int(step), age, values


def summarize(label, frames):
    for step, age, values in frames:
        yield (label, step, age, len(values), values[0], min(values), max(values),
               sum(v < CROSS for v in values), sum(v == CROSS for v in values))


if __name__ == "__main__":
    compact, parent, child = map(Path, sys.argv[1:])
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["run", "step", "age_yr", "zones", "centre", "min", "max",
                     "below_crossover", "ambiguous"])
    for label in ("eulerian_abn02", "eulerian_abn02_0p03", "eulerian_abn02_clean"):
        writer.writerows(summarize(label, profiles(compact / label)))
    first, second = list(profiles(parent)), list(profiles(child))
    if first[-1] != second[0]:
        raise ValueError("Branch does not reproduce the shared frame")
    writer.writerows(summarize("Run 54–55", first + second[1:]))
