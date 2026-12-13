"""Check a managed coupled cloud served by Titan against the original local files.

python3 -B scripts/explorer/verify.py URL run27 RUN
Requires a run starting at zero with diagnostics and profiles at every step.
No run data is uploaded. The URL is the explorer root, including any mount path.
"""
import argparse
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
from urllib.parse import urlsplit
from urllib.request import urlopen

SOLVER = ("newton", "gmres", "error_estimate", "rejected_newton", "rejected_error")
ENERGY = ("dE_tot", "flux_work", "src_net", "imbalance", "rel_imbalance",
          "h2_escaped_erg", "h2_held_erg")
TOTALS = ("cumulative_imbalance_erg", "cumulative_abs_h2_erg", "imbalance_per_h2")


def number(text):
    value = float(text)
    return value if math.isfinite(value) else None


def record(rows, step):
    row = next(rows, None)
    if not row or float(row["step"]) != step:
        raise ValueError(f"Expected history at step {step}")
    return row


def check_index(root, meta, entry):
    local = json.loads((root / "export/frames.json").read_bytes())
    names = local["scalars"]
    frames = meta["frames"]
    if not frames or len(frames) != entry["frames"] or entry["step"] != len(frames)-1:
        raise ValueError("Expected every frame from step zero")
    if (len(local["frames"]) < len(frames) or meta["fields"] != local["fields"]
            or meta["scalars"] != names + list(SOLVER + ENERGY + TOTALS)):
        raise ValueError("Index or field definitions differ")
    offset = 0
    drift = escaped = Fraction(0)
    with ((root / "diagnostics.csv").open() as diag,
          (root / "solver.csv").open() as solver,
          (root / "conservation.csv").open() as energy):
        diagnostics, iterations, balances = map(csv.DictReader, (diag, solver, energy))
        for step, frame in enumerate(frames):
            source = local["frames"][step]
            if (source["off"] != offset or frame["off"] != offset
                    or frame["n"] != source["n"] or frame["n"] <= 0):
                raise ValueError(f"Invalid profile layout at step {step}")
            offset += 4 * frame["n"] * len(meta["fields"])
            row = record(diagnostics, step)
            expected = [number(row[k]) for k in names]
            if expected != source["s"]:
                raise ValueError(f"Local diagnostics and index differ at step {step}")
            if step:
                stats, budget = record(iterations, step), record(balances, step)
                for key in ("time_s", "dt_s"):
                    if float(stats[key]) != float(row[key]):
                        raise ValueError(f"Solver clock differs at step {step}")
                expected.extend(number(stats[k]) for k in SOLVER)
                expected.extend(number(budget[k]) for k in ENERGY)
                # Exact sums of the CSV decimals, independent of server arithmetic.
                drift += Fraction(budget["imbalance"])
                escaped += abs(Fraction(budget["h2_escaped_erg"]))
                expected.extend((float(drift), float(escaped), float(drift/escaped) if escaped else None))
            else:
                expected.extend([None] * (len(SOLVER) + len(ENERGY) + len(TOTALS)))
            for key, actual, value in zip(meta["scalars"], frame["s"], expected, strict=True):
                if actual != value:
                    raise ValueError(f"Served {key} differs at step {step}")
    return offset


def check_profiles(root, stream, size):
    with (root / "export/frames.f32").open("rb") as local:
        remaining = size
        while remaining:
            data = stream.read(min(remaining, 1 << 20))
            if not data or data != local.read(len(data)):
                raise ValueError(f"Profile mismatch in chunk starting at byte {size-remaining}")
            remaining -= len(data)
        if stream.read(1):
            raise ValueError("Profile bytes beyond published frames")


def verify(url, name, root):
    base = urlsplit(url)._replace(query="", fragment="").geturl().rstrip("/") + "/data/"
    with urlopen(base + "runs.json", timeout=30) as response:
        entry, = [r for r in json.load(response)["runs"] if r["name"] == name]
    digest = hashlib.sha256((root / "provenance.json").read_bytes()).hexdigest()
    if entry["provenance_id"] != digest:
        raise ValueError("Different run provenance")

    def fetch(key):
        return urlopen(f"{base}{name}/{key}?v={entry['version']}", timeout=30)

    with fetch("frames.json") as response:
        size = check_index(root, json.load(response), entry)
    with fetch("frames.f32") as response:
        check_profiles(root, response, size)
    return dict(run=name, frames=entry["frames"], profile_bytes=size,
                provenance_id=digest, version=entry["version"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("url")
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    print(json.dumps(verify(**vars(parser.parse_args())), indent=2))
