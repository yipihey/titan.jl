"""Check the Run 60 step 151 offline trial against the archived records."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def audit(directory, archive):
    solver = {int(r["step"]): r for r in read(archive/"solver.csv")}
    ledger = {int(r["step"]): r for r in read(archive/"conservation.csv")}
    rows = read(directory/"steps.csv")
    modes = ("control", "free_project", "fixed_control", "fixed_project")
    expected = [(m, k) for m in modes for k in range(150, 152 if m=="free_project" else 154)]
    if [(r["mode"], int(r["k"])) for r in rows] != expected:
        raise ValueError("Incomplete or reordered experiment")
    for mode in modes:
        trial = [r for r in rows if r["mode"] == mode]
        for row in trial:
            k = int(row["k"])
            ref = 153 if mode=="free_project" and k==151 else k
            if (int(row["reference"]) != ref or row["matched"]!="true"
                or any(float(row[x])!=float(solver[ref][x]) for x in ("time_s","time_lo_s"))):
                raise ValueError("Unmatched clock")
            if (k==150 or mode=="control") and row["same"]!="true":
                raise ValueError("Control did not reproduce the saved state")
            if ref==k:
                if float(row["dt_s"])!=float(solver[k]["dt_s"]):
                    raise ValueError("Changed prescribed step")
                if (k==150 or mode=="control") and (
                    int(row["gmres"])!=int(solver[k]["gmres"]) or
                    float(row["imbalance"])!=float(ledger[k]["imbalance"]) or
                    float(row["escaped_erg"])!=float(ledger[k]["h2_escaped_erg"])):
                    raise ValueError("Control differs from saved history")
        # Step 150 restores the original solver history and is excluded.
        group = trial[1:]
        def total(key):
            return math.fsum(float(r[key]) for r in group)
        if total("dt_s") != math.fsum(float(solver[k]["dt_s"]) for k in (151,152,153)):
            raise ValueError("Different duration")
        result = {"mode":mode, "steps":len(group), "dt_s":total("dt_s")}
        for key in ("rejections","rejected_error","gmres","transfers","reuses","niters","bytes"):
            result[key] = sum(int(r[key]) for r in group)
        result.update(wall_s=total("wall_s"), compile_s=total("compile_s"),
                      escaped_erg=total("escaped_erg"), imbalance=total("imbalance"),
                      abs_imbalance=math.fsum(abs(float(r["imbalance"])) for r in group))
        if mode=="control":
            ref_escape = total("escaped_erg")
        result.update(escape_change=total("escaped_erg")/ref_escape-1,
                      abs_per_escape=result["abs_imbalance"]/total("escaped_erg"))
        yield result


if __name__=="__main__":
    report = list(audit(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=report[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(report)
