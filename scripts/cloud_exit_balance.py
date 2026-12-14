"""Join successful Newton exits with H2 stage refreshes on exactly replayed pairs.

Check each branch against the frozen solver tolerance. Compare the actual
held gas rows with the accepted energy ledger, including TR-BDF2 weights.
"""
import argparse
import csv
import math
from pathlib import Path
import sys
import tomllib

from cloud_boundary_work import records
from cloud_prefix import history
from cloud_retry_cost import audit, flag, GAMMA


def exits(folder, tol):
    solves = (r for r in records(folder/"solves.csv") if flag(r,"converged"))
    cap = dict(stalled=max(.5*tol,1e-10),step=max(10*tol,1e-8),
               quasistatic=max(.25*tol,1e-12),rescue=max(.5*tol,1e-10))
    by_solve = {}
    for r,e,g in zip(solves,records(folder/"exits.csv"),records(folder/"gas.csv"),strict=True):
        for key in ("step","solve","theta"):
            if r[key]!=e[key] or e[key]!=g[key]:
                raise ValueError("Wrong exit order")
        if not (e["branch"] in cap and r["stage_dt"]==e["dt"]==g["dt"] and r["niters"]==e["it"]
                and r["trueres"]==e["norm"] and float(e["cap"])==cap[e["branch"]]
                and 0<=float(e["gas_norm"])<=float(e["norm"])<=float(e["cap"])):
            raise ValueError("Unexplained Newton exit")
        if not all(math.isfinite(float(v)) for v in g.values()) or float(g["ratio"])<0:
            raise ValueError("Invalid thermal budget")
        scale = float(e["gas_scale"])
        power = abs(float(e["gas_peak_power"]))
        norm = (power/scale if scale>0 else power)*float(e["gas_weight"])
        if norm!=float(e["gas_norm"]) or not math.isfinite(float(e["gas_power"])):
            raise ValueError("Wrong gas scaling")
        if int(g["thermalized"])==0 and float(g["gas_erg"])!=float(g["dt"])*float(g["combined"]):
            raise ValueError("Wrong gas sum")
        by_solve[int(r["solve"])] = e,g
    return by_solve


def measure(root,pin,folder,anchor):
    stages = audit(root,pin,folder,anchor)
    settings = tomllib.loads((root/"config.toml").read_text())["solver"]
    trial = exits(folder,settings["newton_tol"])
    _,ledger = history(root/"conservation.csv",((k,None) for k in range(1,anchor+2)))
    # TR uses the intermediate increment again in the BDF history.
    b = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
    for k in (anchor,anchor+1):
        accepted = [r for r in stages if r["step"]==k and r["accepted"]]
        gas = []
        for r in accepted:
            e,g = trial[r["last"]]
            gas.append(float(g["gas_erg"])*(1+b if r["stage"]=="midpoint" else 1))
        line = float(ledger[k-1]["h2_escaped_erg"])-float(ledger[k-1]["h2_held_erg"])
        imbalance = float(ledger[k-1]["imbalance"])
        if not all(map(math.isfinite,(line,imbalance))):
            raise ValueError("Nonfinite ledger term")
        peak = max((trial[r["last"]] for r in accepted),key=lambda pair:float(pair[1]["ratio"]))
        e,g = peak
        yield dict(step=k,imbalance_erg=imbalance,gas_erg=math.fsum(gas),
                   line_erg=line,other_erg=math.fsum([imbalance,-line,*(-x for x in gas)]),
                   largest_acoustic_ratio=g["ratio"],node=g["node"],solve=g["solve"],
                   branch=e["branch"],norm=e["norm"],cap=e["cap"],gas_norm=e["gas_norm"],
                   solver_peak_node=e["peak_node"],solver_peak_row=e["peak_row"],
                   reevaluation_gap_erg=float(g["dt"])*(float(g["combined"])-float(e["gas_power"])))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("root","pin","folder"):
        parser.add_argument(name,type=Path)
    parser.add_argument("anchors",nargs="+",type=int)
    args=parser.parse_args()
    rows=[r for k in args.anchors for r in measure(args.root,args.pin,args.folder/str(k),k)]
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
