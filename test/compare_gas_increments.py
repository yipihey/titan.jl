"""Match the gas storage replays to the previous compensated IR solver.

Arguments are the control and trial refinement folders. Each contains
step subdirectories, gravity.csv and balance/{terms,shells}.csv. Use
--states with two external refinement folders to compare HDF5 endpoints.
"""
import argparse
import csv
import math
from pathlib import Path
import sys

from check_refined_balance import summarize
from compare_cloud_states import compare


def steps(folder, step, bins):
    with (folder / str(step) / "substeps.csv").open() as stream:
        return [row for row in csv.DictReader(stream) if int(row["bins"])==bins]


def matched_runs(control,trial,states=None):
    def records(folder):
        return summarize(folder/"balance",folder)
    for base,new in zip(records(control),records(trial),strict=True):
        step,bins = base["step"],base["bins"]
        if (step,bins)!=(new["step"],new["bins"]):
            raise ValueError("Mismatched intervals")
        a,b = (steps(f,step,bins) for f in (control,trial))
        if len(a)!=bins or len(b)!=bins:
            raise ValueError("Expected one accepted step per bin")
        for x,y in zip(a,b,strict=True):
            for k in ("step","bins","bin","from_s","from_lo_s","time_s","time_lo_s","dt_used","mode"):
                if x[k]!=y[k]:
                    raise ValueError(f"Unmatched {k} at step {step}, bins {bins}")
        result = dict(step=step,bins=bins)
        for label,r,sub in (("base",base,a),("trial",new,b)):
            for k in ("imbalance","gas","gas_abs","gas_store","mass_gap_g","gravity","line","remainder"):
                result[label+"_"+k]=r[k]
            result[label+"_outside_gravity"]=r["imbalance"]-r["gravity"]
            result[label+"_rejects"]=sum(int(x["rejected_error"])+int(x["rejected_newton"]) for x in sub)
            result[label+"_newton"]=sum(int(x["niters"]) for x in sub)
            result[label+"_gmres"]=sum(int(x["gmres"]) for x in sub)
        result["T_centre_change_K"]=float(b[-1]["T"])-float(a[-1]["T"])
        result["escape_change_erg"]=math.fsum(float(y["escaped_erg"])-float(x["escaped_erg"])
                                              for x,y in zip(a,b,strict=True))
        if states:
            pair = [f/str(step)/f"bins-{bins}.h5" for f in states]
            fields = {r["field"]:r for r in compare(*pair)}
            if fields["T"]["time_s"]!=float(b[-1]["time_s"]):
                raise ValueError("Wrong checkpoint time")
            result.update(T_max_fractional=fields["T"]["max_fractional"],
                          rho_max_fractional=fields["rho"]["max_fractional"],
                          velocity_max_cm_s=fields["u"]["max_abs"],
                          chemistry_max_abs=fields["x_chem"]["max_abs"])
        if not all(map(math.isfinite,result.values())):
            raise ValueError("Nonfinite comparison")
        yield result


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control",type=Path)
    parser.add_argument("trial",type=Path)
    parser.add_argument("--states",type=Path,nargs=2)
    args = parser.parse_args()
    results = list(matched_runs(args.control,args.trial,args.states))
    writer = csv.DictWriter(sys.stdout,fieldnames=results[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
