"""Check Run 84 gas closure, LW exposure and cost at identical physical times."""
import csv
import math
from pathlib import Path
import subprocess
import sys

from check_native_cloud_lw import read, require
from check_native_lw_collocation import evaluate
from check_native_lw_matched import control, differences


def check_exits(path, tol):
    rows = read(path/"exits.csv")
    require(all(float(r["err"]) == 0 for r in rows), "Re-evaluated gas differs")
    failed = [r for r in rows if float(r["peak"]) > tol]
    require([(r["stage"],r["kind"]) for r in failed] ==
            [("1","step"),("2","rescue"),("3","step")], "Unexpected convergence path")
    for r in rows:
        require(r["accept"] in ("true","false") and 0 <= float(r["merit"]) <= float(r["cap"]) and
                (r["accept"] == "true") == (path.name == "control" or float(r["peak"]) <= tol),
                "Wrong acceptance decision")
    for r in failed:
        if r["kind"] == "step":
            require(float(r["alpha"]) < 1 and float(r["dmax"]) <= tol, "Expected damped step")
        if path.name == "enforce":
            nxt = rows[rows.index(r)+1]
            require(nxt["stage"] == r["stage"] and int(nxt["it"]) > int(r["it"]) and
                    nxt["accept"] == "true", "Missing correction")


def audit(original, root, cases):
    seed = original/"seed"
    dt,tol = control(seed)
    for name in ("conservation","h2_stages","radiation_midpoints","radiation_budget"):
        require((original/"split"/(name+".csv")).read_bytes() ==
                (root/"control"/(name+".csv")).read_bytes(), "Control changed "+name)
    for step in range(104,107):
        file = f"ck/ck_{step:09d}.h5"
        subprocess.run(["h5diff","-q",original/"split"/file,root/"control"/file],check=True)
    for name in cases:
        path = root/name
        _, stats = evaluate(seed,path,2,104,2*dt)
        if name in ("control","enforce"):
            check_exits(path,tol)
        power = read(path/"power.csv")
        require(len(power) == 4*86, "Wrong energy ledger size")
        for i,(e,rad,cost) in enumerate(zip(read(path/"conservation.csv"),
                                            read(path/"radiation_budget.csv"),
                                            read(path/"solver.csv"), strict=True)):
            step = 105+i
            require(int(e["step"]) == int(rad["step"]) == step, "Nonmatching steps")
            rows = [r for r in power if int(r["step"]) == step]
            require([(int(r["id"]),int(r["k"])) for r in rows] ==
                    [(s,k) for s in (2*i+1,2*i+2) for k in range(1,87)], "Incomplete shells")
            require(all(float(r["acoustic"]) > 0 and math.isfinite(float(r["ratio"]))
                        for r in rows), "Invalid energy scale")
            peak = max(abs(float(r["ratio"])) for r in rows)
            require((peak > tol) == (name == "control" and i == 0), "Unexpected thermal closure")
            gas = math.fsum(float(r["gas"]) for r in rows)
            delta = float(e["imbalance"])
            require(float(e["dE_tot"])+float(e["flux_work"])-float(e["src_net"]) == delta,
                    "Inconsistent global energy ledger")
            line = float(e["h2_escaped_erg"])-float(e["h2_held_erg"])
            continuum = float(rad["signed_erg"])
            # At most two stages times 86 shells times six groups rounded
            # in the native sum, as in the original split-step comparison.
            require(abs(math.fsum(float(r["continuum"]) for r in rows)-continuum) <=
                    2*86*6*math.ulp(1.)*float(rad["absolute_erg"]), "Continuum mismatch")
            file = f"ck/ck_{step:09d}.h5"
            yield dict(case=name, step=step, newton=cost["newton"], gmres=cost["gmres"],
                       transfers=cost["h2_transfers"], peak=peak, imbalance=delta,
                       relative=abs(delta/float(e["flux_work"])), gas=gas, h2=line,
                       continuum=continuum, remainder=math.fsum([delta,-gas,-line,-continuum]),
                       **{"interval_"+k:stats[k] for k in
                          ("exposure","correction_exposure","lw_delta","matrices")},
                       **differences(seed/file,path/file))


if __name__ == "__main__":
    rows = list(audit(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or ["control","enforce"]))
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
