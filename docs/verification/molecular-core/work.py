"""Summarize Run 106 accepted TR-BDF2 stages in uninterrupted windows."""
import csv
from pathlib import Path
from statistics import mean
import sys


def prefix(root, name):
    with (root/name).open() as f:
        for row in csv.DictReader(f):
            if int(row["step"]) > 409:
                break
            yield row


def work(root):
    solver = list(prefix(root,"solver.csv"))
    stages = list(prefix(root,"h2_stages.csv"))
    for start,end in [(300,319),(330,349),(392,409)]:
        rows = solver[start-1:end]
        if [int(r["step"]) for r in rows] != list(range(start,end+1)):
            raise ValueError("Incomplete window")
        pairs = []
        for r in rows:
            p = [s for s in stages if s["step"] == r["step"]]
            if (r["mode"] != "trbdf2" or int(r["rejected_error"]) or int(r["rejected_newton"])
                    or [s["stage"] for s in p] != ["midpoint","endpoint"]
                    or any(sum(int(s[k]) for s in p) != int(r[k]) for k in ("newton","gmres"))
                    or not all(0 < float(r[k]) < float("inf") for k in ("dt_s","wall_s"))):
                raise ValueError(f"Check retries and stage accounting at {r['step']}")
            pairs.append(p)
        def avg(key):
            return mean(float(r[key]) for r in rows)
        out = dict(first=start,last=end,wall_s=avg("wall_s"),dt_s=avg("dt_s"),
                   newton=avg("newton"),gmres=avg("gmres"),gmres_per_newton=avg("gmres")/avg("newton"),
                   transfers=avg("h2_transfers"))
        for stage in zip(*pairs):
            for key in ("newton","gmres","solves"):
                out[stage[0]["stage"]+"_"+key] = mean(int(s[key]) for s in stage)
        yield out


if __name__ == "__main__":
    rows = list(work(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
