"""Compare free H₂ replays with the original cloud at the same physical times.

python3 -B test/check_line_sequence.py RUN PREFIX FIRST LAST SEQUENCE [SEQUENCE...]
Check clocks, all recorded peak state differences and stage integrals
independently of Julia. Only the H₂ iteration and tolerance may vary.
"""
import argparse
import csv
from itertools import groupby
from pathlib import Path
import sys
import tomllib

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_line_budget import line_energy
from cloud_prefix import pinned_provenance
from compare_cloud_states import checkpoint_config, read


def rows(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def closure(stages,dt,tol):
    for row in stages:
        if not all(0 <= float(row[name]) <= tol for name in ("relative","thermal")):
            raise ValueError("Stage convergence check failed")
        for key in ("held","escaped"):
            row[key+"_erg_s"] = row[key]
    return [line_energy("trbdf2",dt,stages,key) for key in ("held","escaped")]


def audit(root,prefix,first,last,trial):
    if not 1 <= first < last:
        raise ValueError("Expected two or more consecutive steps")
    steps = range(first,last+1)
    pinned_provenance(root,prefix/"prefix.sha256",range(first-1,last+1))
    work = rows(prefix/"solver.csv")
    ledger = rows(prefix/"conservation.csv")
    config = tomllib.loads((trial/"config.toml").read_text())
    solver = config["solver"]
    tol = solver["h2_coupling_tol"]
    records = rows(trial/"sequence.csv")
    stages = groupby(rows(trial/"closure.csv"),lambda r:int(r["step"]))
    for k,s,(index,group) in zip(steps,records,stages,strict=True):
        a,b = work[k-1],ledger[k-1]
        if index!=k or any(int(r["step"])!=k for r in (a,b,s)) or a["mode"]!="trbdf2":
            raise ValueError("Missing step or incompatible integration")
        base,t,x = read(root/"ck"/f"ck_{k:09d}.h5",precise=True)
        candidate,u,y = read(trial/f"trial-{k}.h5",precise=True)
        cfg = checkpoint_config(base)
        if solver["h2_iteration"]!="secant" or not 0<tol<=cfg["solver"]["h2_coupling_tol"]:
            raise ValueError("Expected secant and equal or tighter line tolerance")
        cfg["solver"].update(h2_iteration="secant",h2_coupling_tol=tol)
        if cfg!=config or cfg!=checkpoint_config(candidate) or x["r"]!=y["r"]:
            raise ValueError("Different grid or settings")
        if t!=u or any(t!=(float(r["time_s"]),float(r["time_lo_s"])) for r in (a,s)):
            raise ValueError("Different clocks")
        dt = float(s["dt_s"])
        if dt!=float(a["dt_s"]) or not dt>0:
            raise ValueError("Different durations")
        if closure(list(group),dt,tol)!=[float(s["held_erg"]),float(s["escaped_erg"])]:
            raise ValueError("Stage powers do not reproduce the reported energy")
        def delta(key,relative=False):
            return max(abs((b-a)/a if relative else b-a) for a,b in zip(x[key],y[key],strict=True))
        checks = dict(max_dT=delta("T"),max_du=delta("u"),max_drho_rel=delta("rho",True),
                      max_dx=delta("x_chem"),max_dp=delta("h2_pops"),centre_K=y["T"][0],
                      centre_rho=y["rho"][0],centre_xH2=y["x_chem_2"][0])
        for key,value in checks.items():
            if value!=float(s[key]):
                raise ValueError(f"Disagreement at step {k} for {key}")
        yield dict(step=k,tol=tol,**checks,delta_centre_K=y["T"][0]-x["T"][0],
                   max_dxH2=delta("x_chem_2"),delta_escape_erg=float(s["escaped_erg"])-float(b["h2_escaped_erg"]),
                   delta_imbalance_erg=float(s["imbalance"])-float(b["imbalance"]))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("prefix",type=Path)
    parser.add_argument("first",type=int)
    parser.add_argument("last",type=int)
    parser.add_argument("trials",type=Path,nargs="+")
    args = parser.parse_args()
    results = [row for trial in args.trials
               for row in audit(args.root,args.prefix,args.first,args.last,trial)]
    writer = csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
