"""Audit equal-duration native H2 and LW replays. PYTHONPATH=scripts."""
import csv
from pathlib import Path
import sys
import tomllib

from check_weak_cloud_step import compare, read, require


def audit(root, step, label):
    name = f"pass/step{step}/{label}"
    run = root/name
    trial = label.startswith("p")
    record = compare(root,name,step,provisional=trial,control_replay=label=="1",report_estimator=True)
    cfg = tomllib.loads((run/"config.toml").read_text())["solver"]
    tol = cfg["h2_coupling_tol"]
    stages = read(run/"h2_stages.csv")
    rows = read(run.with_suffix(".csv"))
    gates = read(run/"decisions.csv") if (run/"decisions.csv").exists() else []
    passed = {int(g["correction"]) for g in gates if g["ok"]=="true"}
    weak = predicted = total = work = 0
    require(len(rows)==sum(int(stage["solves"]) for stage in stages),"Missing refresh")
    require(record["retries"]==0,"Expected no retries")
    for stage,theta in zip(stages,(0.5,1.),strict=True):
        previous = "fresh"
        strict = False
        for i in range(1,int(stage["solves"])+1):
            row = rows.pop(0)
            require(int(row["solves"])==i and float(row["theta"])==theta,"Wrong stage")
            require(row["predicted"]==str(previous!="fresh").lower(),"Invalid predictor")
            require(row["weak"] in ("true","false") and row["method"] in ("fresh","secant","anderson"),
                    "Unknown proposal")
            predicted += previous=="anderson"
            previous = row["method"]
            small = max(float(row[k]) for k in ("thermal","relative"))<=tol
            require(row["small"]==str(small).lower(),"Wrong line convergence")
            if row["weak"]=="true":
                require(trial and not strict and total+int(row["newton"]) in passed,
                        "Unguarded weak solve")
                weak += 1
            strict |= small
        require(row["weak"]==row["predicted"]=="false" and small,"Nonstandard final solve")
        require(all(row[k]==stage[k] for k in ("newton","gmres","relative","thermal")),
                "Inconsistent stage ledger")
        total += int(stage["newton"])
        work += int(stage["gmres"])
    require(not rows and total==record["newton"] and work==int(record["gmres"]),"Invalid costs")
    return dict(**record,weak_solves=weak,anderson=predicted)


if __name__=="__main__":
    root = Path(sys.argv[1])
    rows = [audit(root,step,label) for step in (83,97,116,123)
            for label in (("1","p1") if step<116 else
                          ("1","3","p3") if step==116 else ("1","p1","3","p3"))]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
