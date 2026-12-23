"""Summarize an ABBA cache-capacity replay of one graded step."""
import csv
from pathlib import Path
import sys

FRAMES = {"advance_step!": "step_samples", "_transfer!": "transfer_samples",
          "metal_ions_fixed_hhe": "metal_samples", "_solve_metals_fixed_tup": "solve_samples"}


def profile(directory):
    with (directory / "work.csv").open() as stream:
        cold, warm = csv.DictReader(stream)
    if (cold["pass"], warm["pass"]) != ("cold", "warm") or float(warm["compile"]):
        raise ValueError(f"unexpected warmup in {directory}")
    counts = {}
    for line in (directory / "flat.txt").read_text().splitlines():
        words = line.split()
        if not words or words[-1] not in FRAMES or "@Titan/src/" not in line:
            continue
        key = FRAMES[words[-1]]
        if key in counts:
            raise ValueError(f"ambiguous frame {key}")
        counts[key] = int(words[0])
    return cold, warm, {k: counts[k] for k in FRAMES.values()}


def compare(directories):
    if len(directories) != 4:
        raise ValueError("provide four profile directories in 256 2048 2048 256 order")
    results = []
    same = ("step", "start_sha", "end_sha", "dt_used", "niters", "gmres", "transfers", "reuses")
    for order, (directory, capacity) in enumerate(zip(directories, (256, 2048, 2048, 256)), 1):
        cold, warm, counts = profile(Path(directory))
        reference = results[0] if results else cold
        for key in same:
            if not cold[key] == warm[key] == reference[key]:
                raise ValueError(f"mismatched {key} in {directory}")
        results.append(dict(order=order, capacity=capacity, **warm, **counts))
    return results


if __name__ == "__main__":
    rows = compare(sys.argv[1:])
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
