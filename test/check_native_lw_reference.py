"""Compare accepted trajectories from the same state at the same two-part time."""
import csv
import hashlib
from pathlib import Path
import math
import sys

from check_native_cloud_lw import read, require
from cloud_prefix import valid_advance
from compare_cloud_states import read as state, compare
from lw_budget import paired_peaks
from native_collapse import verify_lines


def control(root, seed):
    original = root/"original"
    for line in (root/"reference.sha256").read_text().splitlines():
        digest, name = line.split()
        require(hashlib.sha256((original/name).read_bytes()).hexdigest() == digest, "Wrong "+name)
    start = "ck/ck_000000133.h5"
    require((seed/start).read_bytes() == (original/start).read_bytes(), "Different initial states")
    config, clock, _ = state(seed/start, precise=True)
    prefix = read(original/"solver.csv")
    tail = read(root/"reference/sequence.csv")
    require(len(prefix) == 9 and tail, "Incomplete comparison")
    for i, row in enumerate(prefix + tail, 134):
        file = original/f"ck/ck_{i:09d}.h5" if i <= 142 else root/f"reference/trial-{i}.h5"
        cfg, stop, fields = state(file, precise=True)
        require(cfg == config and int(row["step"]) == i and
                valid_advance(clock, stop, float(row["dt_s"])) and
                stop == (float(row["time_s"]), float(row["time_lo_s"])), "Clock or input mismatch")
        require(min(fields["E_3"]) > 0, "Nonpositive accepted energy")
        clock = stop
    return file, prefix, tail


def work(root, seed):
    reference, prefix, tail = control(root, seed)
    controls = [(reference, "original", prefix, tail)]
    for n in (1,2,4):
        directory = root/f"tr{n}"
        controls.append((directory/f"ck/ck_{133+n:09d}.h5", f"tr{n}", read(directory/"solver.csv"), []))
    fine = controls[-1][0]
    for ck, name, initial, added in controls:
        directory = root/name
        lines = read(directory/"h2_stages.csv")
        ledger = read(directory/"conservation.csv")
        require(len(lines) == 2*len(initial), "Missing line stages")
        for i, (s, c) in enumerate(zip(initial, ledger, strict=True)):
            pair = lines[2*i:2*i+2]
            require(int(c["step"]) == int(s["step"]) == i+134 and s["mode"] == "trbdf2"
                    and [p["stage"] for p in pair] == ["midpoint","endpoint"]
                    and all(int(p["step"]) == i+134 for p in pair), "Discontinuous ledger")
            verify_lines(pair, c, float(s["dt_s"]), 1.e-6)
        steps = initial + added
        def total(key, other):
            return math.fsum([float(row[key]) for row in ledger] + [float(row[other]) for row in added])
        row = dict(method=name, steps=len(steps), duration=math.fsum(float(r["dt_s"]) for r in steps),
                   rejections=sum(int(r["rejected_newton"])+int(r["rejected_error"]) for r in steps),
                   gmres=sum(int(r["gmres"]) for r in steps),
                   transfers=sum(int(r["h2_transfers"]) for r in initial)+sum(int(r["transfers"]) for r in added),
                   dE=total("dE_tot","dE_tot"), flux_work=total("flux_work","flux_work"),
                   sources=total("src_net","src_net"), imbalance=total("imbalance","imbalance"),
                   escaped=total("h2_escaped_erg","escaped_erg"), held=total("h2_held_erg","held_erg"))
        for label, ref in (("quarter",fine), ("original",reference)):
            for diff in compare(ref, ck):
                if diff["field"] in ("T","rho","x_chem_2","E_3","F_3","h2_pops"):
                    row[label+"_max_abs_"+diff["field"]] = diff["max_abs"]
        lw = paired_peaks(reference,ck)
        row["lw_relative_sup"] = lw["relative_sup"]
        row["lw_gap_zone"] = lw["gap_zone"]
        yield row


if __name__ == "__main__":
    rows = list(work(*map(Path, sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
