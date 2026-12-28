"""Validate equal-clock work and compare H₂ changes with the archived estimate."""
from pathlib import Path
import sys

from graded_front import budgets,compare,read
from graded_crossing import write
from cloud_prefix import file_digest


def verify(folder):
    rows = list(budgets(folder,5))
    diffs = list(compare(folder,folder/"peak.csv",5))
    shell = {r["bins"]:r for r in rows if r["k"]==120}
    if len(rows)!=35 or any(r["step"]!=4916 or r["k"]!=120 for r in diffs):
        raise ValueError("Expected the shell 120 comparison at 4916")
    clock = read(folder/"substeps.csv")[0]
    pairs = set()
    for row in read(folder/"tolerance"/"endpoints.csv"):
        n = int(row["n"])
        key = row["label"],n
        if key in pairs or n!=int(row["i"]) or row["ok"]!="true":
            raise ValueError("Invalid sensitivity endpoint")
        pairs.add(key)
        if (float(row["time"]),float(row["time_lo"]))!=(float(clock["time_s"]),float(clock["time_lo_s"])):
            raise ValueError("Inconsistent endpoint")
        for field in ("T","x"):
            delta = float(row[field])-shell[n][field]
            if delta!=float(row["delta_"+field]) or row["label"]=="control" and delta:
                raise ValueError("Endpoint mismatch")
    if pairs!={("control",4),("line",4),*(("newton",n) for n in (1,2,4,8))}:
        raise ValueError("Incomplete stopping tolerance study")
    return rows,diffs


if __name__=="__main__":
    root,folder = map(Path,sys.argv[1:])
    rows,diffs = verify(folder)
    write(folder/"budget.csv",rows)
    write(folder/"difference.csv",diffs)
    write(folder/"inputs.csv",[dict(step=i,sha256=file_digest(root/"ck"/f"ck_{i:09d}.h5"))
                               for i in (4915,4916)])
