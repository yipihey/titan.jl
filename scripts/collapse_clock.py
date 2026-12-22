"""Compare accepted density curvature with free fall and the ideal H2 equilibrium trend."""
import csv
from math import log,sqrt,isfinite,ulp
from pathlib import Path
import sys
from cloud_dissociation import dissociation_constant, partition, read_states

def molecular_fraction(ratio):
    """Neutral H/H2 only, ratio = K_diss/n_H = 2(1-x)^2/x."""
    if not isfinite(ratio) or ratio<0:
        raise ValueError("Invalid K/n_H")
    return 1/(1+ratio/4+sqrt(ratio)*sqrt(8+ratio)/4)


def curvature(row):
    """Logarithmic TR-BDF2 estimator for density, temperature and species."""
    if row.get("family","rho") not in ("rho","T","x"):
        raise ValueError("Expected a density, temperature or chemistry peak")
    offset = float(row.get("scale",0))
    a,b,c = (log(float(row[k])+offset) for k in ("before","mid","after"))
    g = 2-sqrt(2)
    return float(row.get("weight",1))*(1-g)/3*abs((c-b)/(1-g)-(b-a)/g)/float(row["rtol"])


def measure(root,history,tables):
    levels = read_states(tables)
    with history.open() as f:
        data = list(csv.DictReader(f))
    steps = [int(r["step"]) for r in data]
    if not steps or steps != list(range(steps[0],steps[-1]+1)):
        raise ValueError("Missing core history")
    with (root/"step_errors.csv").open() as f:
        errors = []
        for r in csv.DictReader(f):
            k = int(r["step"])
            if steps[0]<=k<=steps[-1] and r["accepted"]=="true":
                errors.append(r)
                if k==steps[-1]:
                    break
    if [int(r["step"]) for r in errors] != steps:
        raise ValueError("Missing accepted estimates")
    prev = None
    for row,err in zip(data,errors,strict=True):
        if (err["family"]!="rho" or float(err["scale"])!=0 or float(err["weight"])!=1
                or float(err["dt_s"])!=float(row["dt_s"])):
            raise ValueError("Expected unweighted density control at the recorded duration")
        e = curvature(err)
        # Each library log can differ by a last bit. The middle log
        # enters both slopes. Their combined coefficient after scaling
        # is 1/(3*g), so two ulps per log fit within 4/(3*g) ulps.
        rounding = 4*max(ulp(log(float(err[k]))) for k in ("before","mid","after"))
        bound = rounding/(3*(2-sqrt(2))*float(err["rtol"])) + 8*ulp(e)
        saved = float(err["value"])
        if not isfinite(e) or not isfinite(saved) or abs(e-saved)>bound:
            raise ValueError("Density curvature mismatch")
        T,n = float(row["T_c"]),float(row["nH_ref"])
        K = dissociation_constant(T,partition(T,levels))
        yield dict(step=row["step"],shell=err["k"],error=e,dt_per_tff=float(row["dt_s"])/float(row["tff_s"]),
                   K_over_n=K/n,ideal_xH2=molecular_fraction(K/n),xH2=row["xH2"],
                   dlogK_dlogn=None if prev is None else log(K/prev[0])/log(n/prev[1]))
        prev = K,n


if __name__=="__main__":
    rows = list(measure(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
