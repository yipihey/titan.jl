"""Compare the replacement nz100 launch with Run 110 at common surface masses."""
import csv
import hashlib
from pathlib import Path
import sys

from compare import history, interval

PREFIX = "02b523850b1b6bba8dd6eac59dc5e6fecdf5b5616a533fd93c14501adc3dcb9f"


def compare(fresh, continuation):
    # This directory is reused between launches. Only read completed rows.
    with (fresh / "steps_eulerian.csv").open("rb") as stream:
        digest = hashlib.sha256(b"".join(stream.readline() for _ in range(489)))
    if digest.hexdigest() != PREFIX:
        raise ValueError("expected replacement nz100 launch through step 488")
    for name, root, last in [("fresh100", fresh, 488), ("run110", continuation, 6710)]:
        track = history(root, last)
        for low, high in [(0.01, 0.1), (0.1, 0.3), (0.01, 0.3),
                          (0.01, 0.38), (0.01, 0.4)]:
            yield name, low, high, *interval(track, low, high)


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("run low high first last count start_Msun end_Msun end_T_K years mean_dt_s median_dt_s mean_wall_s median_wall_s total_wall_s sim_s_per_wall_s mean_iters rejects".split())
    for name, *values in compare(*map(Path, sys.argv[1:])):
        writer.writerow([name, *(f"{x:.10g}" for x in values)])
