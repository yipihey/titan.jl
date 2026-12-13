"""Check a failed cloud clock and measure the final interval of lost energy differences.

python3 -B scripts/cloud_stop.py PREFIX LEDGER_DIR
First verify PREFIX with cloud_prefix.py and recompute LEDGER_DIR with h2_interval.jl.
"""
import csv
import math
from pathlib import Path
import sys
import tomllib


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def measure(root, ledger):
    status = tomllib.loads((root/"status.toml").read_text())
    latest = tomllib.loads((root/"latest.toml").read_text())
    hashes = dict(reversed(line.split()) for line in (root/"prefix.sha256").read_text().splitlines())
    if hashes["ck/"+latest["file"]] != latest["sha256"]:
        raise ValueError("Different final checkpoint")
    count, time = status["step"], status["time_s"]
    attempt = status["attempt_dt_s"]
    if (status["state"] != "failed" or status["failure_mode"] != "time_resolution"
            or count != latest["step"] or status["checkpoint"] != latest["file"]
            or not 0 < attempt < time < math.inf or time + attempt != time):
        raise ValueError("Expected a clock precision stop at the latest checkpoint")
    steps = read(root/"solver.csv")
    budget = read(root/"conservation.csv")
    increments = read(ledger/"increments.csv")
    summary, = read(ledger/"intervals.csv")
    if (len(steps) != count or int(summary["steps"]) != count or
            float(summary["t_s"]) != time or float(steps[-1]["time_s"]) != time
            or float(steps[-1]["dt_s"]) != status["dt_s"]):
        raise ValueError("Inconsistent end of interval")
    last = 0
    for k,(s,b,d) in enumerate(zip(steps,budget,increments,strict=True),1):
        if any(int(r["step"]) != k for r in (s,b,d)) or d["run"] != summary["run"]:
            raise ValueError("Mismatched step or run")
        if float(b["dE_tot"]) != 0:
            last = k
        elif float(d["dE_erg"]) != -float(d["dE_rounding_erg"]):
            raise ValueError("Inconsistent energy difference")
    if not 0 < last < count:
        raise ValueError("Need a final sequence of vanishing energy differences")
    def total(data,key):
        return math.fsum(float(row[key]) for row in data[last:])
    escaped = math.fsum(abs(float(b["h2_escaped_erg"])) for b in budget[last:])
    return dict(run=summary["run"],first=last+1,stop=count,time_s=time,
                spacing_s=math.ulp(time),attempt_s=attempt,last_dt_s=status["dt_s"],
                clock_s=time-float(steps[last-1]["time_s"]),duration_s=total(steps,"dt_s"),
                wall_s=total(steps,"wall_s"),gmres=int(total(steps,"gmres")),
                escaped_abs_erg=escaped,reported_erg=total(budget,"imbalance"),
                reduced_erg=total(increments,"imbalance_erg"),
                reduced_over_lines=total(increments,"imbalance_erg")/escaped if escaped else None)


if __name__ == "__main__":
    data = measure(Path(sys.argv[1]),Path(sys.argv[2]))
    writer = csv.DictWriter(sys.stdout, fieldnames=data, lineterminator="\n")
    writer.writeheader()
    writer.writerow(data)
