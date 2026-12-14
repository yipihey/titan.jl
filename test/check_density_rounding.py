"""Verify and summarize independent, frozen-flux continuity probes."""
import csv
from math import fsum, sqrt, ulp
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_ledger_balance import rows, consistent


def summarize(probe,ledger):
    data = list(rows(probe))
    i = 0
    for run in rows(ledger):
        step,n = int(run["step"]),int(run["bins"])
        samples = data[i:i+n*200]
        i += len(samples)
        if [(x["step"],x["bins"],x["seq"],x["k"],x["stage"]) for x in samples]!=[
                (step,n,s,k,g) for s in range(1,n+1) for k in range(1,101) for g in (1,2)]:
            raise ValueError("Missing or out-of-order stages")
        for x in samples:
            if x["rho"]<=0 or x["V"]<=0 or ulp(x["rho"])*x["V"]!=x["spacing_g"]:
                raise ValueError("Invalid mass spacing")
            for key in ("current","shifted","nearest"):
                change = x[key+"_steps"]*x["spacing_g"]
                gap = x["initial_g"]+change
                scale = abs(x["initial_g"])+abs(change)
                consistent(gap,x[key+"_g"],scale,3)
                if abs(x["nearest_g"])>abs(x[key+"_g"]):
                    raise ValueError("Nearest density was not optimal")
        # The recorded dt weights are rounded in the ledger. The
        # independent probe holds the TR duration unweighted until here.
        def weight(x):
            return 1+(sqrt(2)-1)/2 if x["stage"]==1 else 1.
        mass = fsum(weight(x)*x["initial_g"] for x in samples)
        for first in (1,91):
            group = [x for x in samples if x["k"]>=first]
            stats = dict(step=step,bins=n,first=first,count=len(group),
                         integrated_gap_g=mass,ledger_gap_g=run["mass_gap_g"])
            for key in ("initial","current","shifted","nearest"):
                values = [weight(x)*x[key+"_g"] for x in group]
                stats[key+"_g"]=fsum(values)
                stats[key+"_abs_g"]=fsum(map(abs,values))
                if key in ("current","shifted"):
                    stats[key+"_miss"]=sum(x[key+"_steps"]!=x["nearest_steps"] for x in group)
            for sign,name in ((1,"up"),(-1,"down")):
                stats[name+"_stuck"]=sum(x["current_steps"]==0 and sign*x["nearest_steps"]>0
                                         for x in group)
            stats["off_nearest"]=sum(x["nearest_steps"]!=0 for x in group)
            stats["max_abs_log_step"]=max(abs(x["d"]) for x in group)
            yield stats
    if i!=len(data):
        raise ValueError("Unaccounted records")


if __name__=="__main__":
    result = list(summarize(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
