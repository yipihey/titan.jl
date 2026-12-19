#!/usr/bin/env python3
"""perfsum.py <run dir> ... : accepted steps, Newton rejections (delta fail_tr+fail_bdf over the window), dt median/min/max, DTERR limiter histogram (perf.csv dtlim = var@zone)."""
import csv, collections, statistics as st, sys, re
for d in sys.argv[1:]:
    rows = list(csv.DictReader(open(d + "/perf.csv")))
    dt = [float(x["dt_s"]) for x in rows]; c = collections.Counter(x["dtlim"] for x in rows)
    cv = collections.Counter(x["dtlim"].split("@")[0] for x in rows)
    ft = int(rows[-1]["fail_tr"]) - int(rows[0]["fail_tr"]); fb = int(rows[-1]["fail_bdf"]) - int(rows[0]["fail_bdf"])
    txt = open(d + "/run.out", errors="replace").read()
    err = len(re.findall(r"DTERR reject[^\n]* err ", txt)); nf = len(re.findall(r"DTERR reject[^\n]*Newton failure", txt))
    print("%s: accepted %d, Newton rejections (DTERR reject lines) %d, fail_tr+fail_bdf delta %d+%d, err rej %d | dt med %.4g min %.4g max %.4g, t_sim %.4g s" %
          (d.split("/")[-1], len(rows), nf, ft, fb, err, st.median(dt), min(dt), max(dt), sum(dt)))
    print("   limiter var:", dict(cv.most_common(6)), "| var@zone:", c.most_common(8))
