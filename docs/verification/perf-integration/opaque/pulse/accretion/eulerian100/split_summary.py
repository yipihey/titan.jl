"""Compare the experimental force split against both archived 7214 controls."""
import csv
import math
import sys
from pathlib import Path

from compare import rows
from replay_summary import fields


def compare(control, experiment):
    base = list(rows(control / "steps.csv"))
    trial = list(rows(experiment / "steps.csv"))
    for n in (1, 2):
        test = [r for r in trial if int(r["n"])==n]
        if len(test)!=n:
            raise ValueError("incomplete split trajectory")
        final = test[-1]
        t, rho, u = fields(experiment / f"split-{n}.h5")
        if t[132]!=float(final["T133"]):
            raise ValueError("split endpoint does not match history")
        for flag in ("true","false"):
            before = [r for r in base if int(r["n"])==n and r["correct"]==flag]
            if [(r["dt"],r["time"],r["time_lo"]) for r in test] != [
                    (r["dt"],r["time"],r["time_lo"]) for r in before]:
                raise ValueError("different clocks")
            t0,rho0,u0 = fields(control / f"n{n}-{flag}.h5")
            if t0[132]!=float(before[-1]["T133"]):
                raise ValueError("control endpoint does not match history")
            out = [n, "thermal" if flag=="true" else "off"]
            for history in (before,test):
                out.extend([math.fsum(float(r["imbalance"]) for r in history),
                            history[-1]["dT133"],history[-1]["E131"]])
            for a,b,relative in ((t,t0,True),(rho,rho0,True),(u,u0,False)):
                delta = [(x-y)/y if relative else x-y for x,y in zip(a,b,strict=True)]
                k = max(range(len(delta)),key=lambda j:abs(delta[j]))
                out.extend([k+1,delta[k]])
            yield out


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("n control base_imbalance base_dT133 base_E131 split_imbalance "
                     "split_dT133 split_E131 zone_T dT_over_T zone_rho drho_over_rho "
                     "face_u du_cm_s").split())
    writer.writerows(compare(*map(Path,sys.argv[1:])))
