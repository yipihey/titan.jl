"""Audit paired TR-BDF2 refinement records from a graded, fixed Eulerian cloud."""
import csv
from math import fsum, sqrt
from pathlib import Path
import sys

from central_h2_budget import tracer_change
from refinement_cost import interval, stamp
from collapse_clock import curvature


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def budget(rows):
    first,last = rows[0],rows[-1]
    def integral(field):
        return fsum(float(r["dt_used"])*w*field(r,stage)
                    for r in rows for stage,w in (("tr",1/sqrt(2)),("end",1-1/sqrt(2))))
    def total(key):
        return integral(lambda r,s:float(r[s+"_"+key]))
    adv = integral(lambda r,s:float(r[s+"_in_g_s"])*float(r[s+"_face_x"]))
    return tracer_change(float(first["initial_g"]),float(first["initial_x"]),
                         float(last["final_g"]),float(last["final_x"]),
                         total("in_g_s"),adv,total("mix_g_s"),total("chem_g_s"))


def analyze(run,folder):
    res = read(folder/"resolution.csv")
    step = int(res[0]["step"])
    with (run/"solver.csv").open() as f:
        solver = [r for r in csv.DictReader(f) if int(r["step"]) in (step-1,step)]
    start,stop = (stamp(r,"time") for r in solver)
    with (run/"step_errors.csv").open() as f:
        peak = next(r for r in csv.DictReader(f) if int(r["step"])==step and r["accepted"]=="true")
    work,trans = read(folder/"substeps.csv"),read(folder/"convection.csv")
    if [int(r["bins"]) for r in res]!=[1,2,4] or len(work)!=len(trans) or len(work)!=7:
        raise ValueError("Expected one accepted TR-BDF2 step per bin")
    for result in res:
        n = int(result["bins"])
        rows = [r for r in work if int(r["bins"])==n]
        terms = [r for r in trans if int(r["bins"])==n]
        if len(rows)!=n or stamp(result,"time")!=stop or int(result["step"])!=step:
            raise ValueError("Inconsistent resolution record")
        interval(rows,start[0],stop[0],n,tails=(start[1],stop[1]),free_dt=float(solver[-1]["dt_s"]))
        raw = []
        for i,(r,s) in enumerate(zip(rows,terms,strict=True),1):
            if (int(r["step"])!=step or int(r["bin"])!=i or
                    any(r[key]!=s[key] for key in ("step","bin","from_s","time_s","dt_used"))):
                raise ValueError("Mismatched substep")
            raw.append(curvature(dict(before=s["initial_rho"],mid=s["stage_rho"],
                                      after=s["final_rho"],rtol=peak["rtol"])))
        if result["xH2"]!=terms[-1]["final_x"]:
            raise ValueError("Wrong endpoint")
        yield dict(step=step,bins=n,original_shell=peak["k"],original_weight=peak["weight"],
                   unweighted_central_max=max(raw),controller_max=max(float(r["err_est"]) for r in rows),
                   convective_heat_erg=fsum(float(s["convective_heat_erg"]) for s in terms),**budget(terms))


if __name__=="__main__":
    data = [r for folder in sys.argv[2:] for r in analyze(Path(sys.argv[1]),Path(folder))]
    writer = csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
