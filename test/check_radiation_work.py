"""Compare two first-shell IR residual replays of the same stored states.

python3 -B test/check_radiation_work.py RUN BASE.csv TRIAL.csv
Use the original managed cloud. No checkpoint is modified.
"""
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from cloud_acoustics import fixed_steps


def rows(path):
    with path.open() as file:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(file)]


def compare(root, base, trial):
    first, last = int(base[0]["step"]), int(base[-1]["step"])
    history = fixed_steps(root, first, last)
    worst = 0.
    for item, a, b in zip(history, base, trial, strict=True):
        k,_,t,dt,prior,s,_ = item
        common = a.keys() - {"work", "total", "scale"}
        if a.keys() != b.keys() or any(a[key] != b[key] for key in common):
            raise ValueError(f"Changed inputs or transport at step {k}")
        r = s["r"][1]
        expected = (k,t,dt,*s["E_1"][:2],s["u"][1],s["F_1"][1])
        if tuple(a[key] for key in ("step","time_s","dt_s","E","other","u","flux")) != expected:
            raise ValueError(f"Different checkpoint at step {k}")
        # V/A = r/3 at the origin. The Julia reduction evaluates V and A
        # separately, requiring at most eight rounded products and divisions.
        measured = (prior["E_1"][0]-a["E"])/dt*(r/3)
        if abs(measured-a["measured"]) > 8*math.ulp(measured):
            raise ValueError(f"Different measured change at step {k}")
        for row, policy in ((a,"centred"), (b,"donor")):
            if not all(map(math.isfinite,row.values())) or row["scale"] <= 0:
                raise ValueError(f"Nonfinite data or missing scale at step {k}")
            terms = [row[key] for key in ("flux","advect","edge","drag","exchange")]
            gap = max(abs(row["work"]-row[policy]),
                      abs(math.fsum([*terms,row[policy],-row["total"]])))
            # Include the pressure itself in the 1-norm when fluxes cancel.
            # One spacing per operation covers the area factors, six-term
            # sum and the mass-weighted pressure reconstruction.
            scale = math.fsum(map(abs,[*terms,row[policy],row["total"]]))
            worst = max(worst, gap/math.ulp(scale))
            if gap > 32*math.ulp(scale):
                raise ValueError(f"Inconsistent {policy} pressure at step {k}")
    return len(base), worst


if __name__ == "__main__":
    run, a, b = map(Path,sys.argv[1:])
    count, gap = compare(run,rows(a),rows(b))
    print(f"{count} matched states, largest discrepancy {gap:.3g} spacings of the flux scale")
