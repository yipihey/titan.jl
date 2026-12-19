"""Cross-check, refine and summarize the ABN02 and stellar face experiments."""
import csv
import math
from pathlib import Path
import sys

from parcel_history import data, replay


def check_cloud(history, verified):
    """The 100- and 103-shell endpoint exports have independent replays."""
    with verified.open() as file:
        for (step,r),s in zip(sorted(history.items()),csv.DictReader(file),strict=True):
            for key,stored in (("step","step"), ("zone","face"), ("time_s","time_s"),
                               ("r_cm","radius_cm"), ("speed","speed_cm_s"), ("flux","replay_flux"),
                               ("cp","cp"), ("delta","delta")):
                if r[key]!=float(s[stored]):
                    raise ValueError(f"Different {key} at step {step}")
            if abs(r["power"]-float(s["power_erg_s"]))>float(s["error_erg_s"]):
                raise ValueError("Inconsistent first-face power")


def cases(root, here):
    branch = root/"drivers/detachment/evolution"
    begin = data(branch/"faces.csv")[83]
    end = data(branch/"end128/faces.csv")[83]
    if max(begin)+1!=min(end):
        raise ValueError("Run 41 interval gap")
    yield "outer",begin|end,(8,32,128)
    star = data(here/"star.csv")
    if set(star)!=set(range(1,100)) or set(star[1])!=set(range(11)):
        raise ValueError("Incomplete stellar replay")
    for k,v in star.items():
        # Every stellar face must reproduce the solver flux.
        list(replay(v,1))
    peak = max(star,key=lambda k:star[k][10]["speed"])
    yield "stellar",star[peak],(8,32,128)
    for grid in ("base","fine"):
        original = data(here/(grid+"-original.csv"))[1]
        check_cloud(original,root.parent/f"combined/core/contrast-{grid}.csv")
        for mode in ("original","pressure","frozen"):
            name = grid+"-"+mode
            states = data(here/(name+".csv"))[1]
            if states.keys()!=original.keys() or any(
                    r[key]!=original[step][key] for step,r in states.items()
                    for key in ("time_s","zone","rho","T","speed","r_cm","g")):
                raise ValueError("Different background history")
            yield name,states,(128,512,2048)


def audit(root, here):
    for label,states,levels in cases(root,here):
        previous = None
        for n in levels:
            current = list(replay(states,n))
            if previous:
                def error(key):
                    scale = max(abs(r[key]) for r in current)
                    return max(abs(a[key]-b[key]) for a,b in zip(current,previous,strict=True))/scale
                print(label,n,"max changes / peak",*(f"{error(k):.4g}" for k in
                      ("theta","theta_density","power_t","heat_t")),file=sys.stderr)
            previous = current
        for row in current:
            yield dict(case=label,n=n,**row)


if __name__ == "__main__":
    for i,row in enumerate(audit(Path(sys.argv[1]),Path(sys.argv[2]))):
        if not i:
            writer = csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
