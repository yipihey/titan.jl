"""Run with PYTHONPATH=scripts. Arguments are Run 110, its observer CSV,
Run 111, its observer CSV and a fresh output directory."""
import csv
import io
import sys
from pathlib import Path

from allocation_windows import summarize
from cloud_prefix import clock_after, file_digest
from compare_cloud_states import read
from graded_crossing import crossing, write
from refinement_cost import remaining, stamp
from watch_allocations import validate_history


def history(root, log, last, run):
    stream = io.StringIO(log.read_text())
    validate_history(root, stream, file_digest(root/"provenance.json"))
    stream.seek(0)
    rows = list(csv.DictReader(stream))
    summarize(rows, 955, last)
    samples = []
    for row in rows:
        step = int(row["step"])
        if not 955 <= step <= last:
            continue
        path = root/"ck"/f"ck_{step:09d}.h5"
        digest = file_digest(path)
        _, clock, state = read(path, include_h2=False, precise=True)
        if step == 955:
            start = clock
        elif clock_after(previous, float(row["dt_s"])) != clock:
            raise ValueError("Clock discontinuity")
        if stamp(row, "time") != clock or digest != file_digest(path):
            raise ValueError("Unmatched observer or changed checkpoint")
        previous = clock
        samples.append(dict(run=run, step=step, elapsed=remaining(start, clock),
                            r_in=state["r"][65], r_out=state["r"][66],
                            x=state["x_chem_2"][65], T=state["T"][65],
                            T_c=state["T"][0], sha256=digest))
    return start, samples, rows


def main(parent, log, branch, trial_log, out):
    groups = [history(parent, log, 978, 110), history(branch, trial_log, 968, 111)]
    samples = [s for _, series, _ in groups for s in series]
    if len({(s["r_in"], s["r_out"]) for s in samples}) != 1:
        raise ValueError("Shell boundaries differ")
    if len({(t, s[0]["x"], s[0]["T"], s[0]["T_c"]) for t, s, _ in groups}) != 1:
        raise ValueError("Unequal starting samples")
    results = []
    for level in (0.15, 0.10, 0.05):
        for _, series, rows in groups:
            a, b, t = crossing(series, "x", level)
            work = summarize(rows, 956, b["step"])
            results.append(dict(run=b["run"], level=level, lower=a["elapsed"],
                                seconds=t, upper=b["elapsed"], **work))
    out.mkdir()
    write(out/"samples.csv", samples)
    write(out/"crossings.csv", results)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
