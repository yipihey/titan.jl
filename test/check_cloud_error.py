"""Reproduce local error estimates and retry factors from a cloud trace.

Add --split to distinguish the effect of the log coordinate from curvature
of the recorded abundance when a chemical species controls the step.
"""
import argparse
import csv
from itertools import groupby
import math
from pathlib import Path
import subprocess
import sys
import tomllib

from check_radiation_trace import GAMMA, rows
from cloud_prefix import pinned_provenance
from compare_cloud_states import read


def estimate(row):
    family = row["family"]
    values = [float(row[k]) for k in ("before","mid","after")]
    scale,weight,rtol = (float(row[k]) for k in ("scale","weight","rtol"))
    assert 0<=weight<=1 and scale>=0 and rtol>0
    linear = family in ("u","w")
    if not linear:
        values = [math.log(x+scale) for x in values]
    a,b,c = values
    left,right = 1/GAMMA,1/(1-GAMMA)
    multiplier = weight*((1-GAMMA)/3)
    denominator = rtol*scale if linear else rtol
    value = multiplier*abs((c-b)*right-(b-a)*left)/denominator
    # Allow two ulps per log for the two math libraries, propagated
    # through the divided differences, plus the final arithmetic.
    uncertainty = 0 if linear else 2*multiplier/denominator*(
        left*math.ulp(a)+(left+right)*math.ulp(b)+right*math.ulp(c))
    assert abs(value-float(row["value"]))<=uncertainty+8*math.ulp(value)


def coordinate(r,state):
    name = {"E":"E_", "x":"x_chem_", "y":"Y_nuc_"}.get(r["family"])
    field = name+r["component"] if name else r["family"]
    return state[field][int(r["k"])-1]


def signed_abundance_error(row,offset,mid):
    a,b,c = (math.log(x+offset) for x in (float(row["before"]),mid,float(row["after"])))
    return (float(row["weight"])*((1-GAMMA)/3)*
            ((c-b)*(1/(1-GAMMA))-(b-a)*(1/GAMMA))/float(row["rtol"]))


def abundance_error(row,offset):
    """Vary only the log offset, holding all three sampled abundances fixed."""
    return abs(signed_abundance_error(row,offset,float(row["mid"])))


def split_winner(row):
    result = {k:row[k] for k in ("step","attempt","accepted","family","component","k","value")}
    if row["family"]=="x":
        start,mid,end,offset = (float(row[k]) for k in ("before","mid","after","scale"))
        # A line in abundance is curved in log(abundance + offset).
        # At fixed endpoints the stage displacement contributes the
        # remaining signed term. Opposite signs imply cancellation.
        line = start + GAMMA*(end-start)
        signed = signed_abundance_error(row,offset,mid)
        coordinate = signed_abundance_error(row,offset,line)
        result.update(linear_mid=line,mid_delta=mid-line,log_term=coordinate,
                      stage_term=signed-coordinate,signed_total=signed)
    return result


def check(root,prefix,trial):
    logs = {r["step"]:r for r in rows(prefix/"solver.csv")}
    surface = {int(float(r["step"])):r for r in rows(prefix/"diagnostics.csv")}
    data = rows(trial/"errors.csv")
    steps = set(int(r["step"]) for r in data)
    pinned_provenance(root,prefix/"prefix.sha256",steps | {k-1 for k in steps})
    rtol = tomllib.loads((root/"config.toml").read_text())["solver"]["dterr_rtol"]
    for step,history in groupby(data,key=lambda r:r["step"]):
        s = logs[step]
        assert s["mode"]=="trbdf2" and int(s["rejected_newton"])==0
        folder = trial/step
        subprocess.run(["h5diff","-q",folder/"bins-1.h5",root/"ck"/f"ck_{int(step):09d}.h5"],check=True)
        states = [read(path)[2] for path in (root/"ck"/f"ck_{int(step)-1:09d}.h5",
                                            folder/"tr-stage-only.h5",folder/"bins-1.h5")]
        info, = rows(folder/"substeps.csv")
        attempts = [(float(dt),list(g)) for dt,g in groupby(history,key=lambda r:r["dt"])]
        assert len(attempts)==int(s["rejected_error"])+1
        expected = float(info["proposal_s"])
        for i,(dt,terms) in enumerate(attempts,1):
            assert math.isclose(expected,dt,rel_tol=4*sys.float_info.epsilon)
            assert sorted(r["family"] for r in terms)==["E","T","rho","u","w","x","y"]
            winner = max(terms,key=lambda r:float(r["value"]))
            peak = float(winner["value"])
            accepted = i==len(attempts)
            for r in terms:
                estimate(r)
                assert float(r["rtol"])==rtol and float(r["emax"])==peak
                assert float(r["limit"])==1.2 and (peak<=1.2)==accepted
                assert coordinate(r,states[0])==float(r["before"])
                if accepted:
                    assert coordinate(r,states[1])==float(r["mid"])
                    assert coordinate(r,states[2])==float(r["after"])
            if accepted:
                assert dt==float(s["dt_s"]) and peak==float(s["error_estimate"])
            else:
                expected = dt*max(.2,min(.7,.8*peak**(-.5)))
            extra = {}
            if winner["family"]=="x":
                k = int(winner["k"])
                temp = next(r for r in terms if r["family"]=="T")
                other = max(float(r["value"]) for r in terms if r["family"]!="x")
                extra = dict(max_nonchemical=other,peak_T_error=temp["value"],peak_T_shell=temp["k"],
                             half_offset=abundance_error(winner,float(winner["scale"])/2),
                             twice_offset=abundance_error(winner,2*float(winner["scale"])))
                if accepted:
                    diag = surface[int(step)]
                    rin,rout = (v/6.957e10 for v in states[-1]["r"][k-1:k+1])
                    extra.update(rin_solar=rin,rout_solar=rout,T_K=states[-1]["T"][k-1],
                                 rho=states[-1]["rho"][k-1],
                                 bounded_by_surface_and_shock=int(
                                     rin==float(diag["R_surface"]) and rout==float(diag["R_accretion_shock"])))
            yield dict(attempt=i,accepted=int(accepted),**winner,**extra)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("root","prefix","trial"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--split",action="store_true")
    args = parser.parse_args()
    winners = list(check(args.root,args.prefix,args.trial))
    if args.split:
        winners = [split_winner(row) for row in winners]
    fields = dict.fromkeys(key for row in winners for key in row)
    writer = csv.DictWriter(sys.stdout,fieldnames=fields,lineterminator="\n")
    writer.writeheader()
    writer.writerows(winners)
