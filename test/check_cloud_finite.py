"""Check both local finite-time responses against independent gas and chemistry probes."""
import csv
import math
from pathlib import Path
import sys

from check_cloud_drivers import rows


def checked(root,out,model):
    key = ["step","zone"]
    anchor = rows(root/"chemistry.csv",key)
    rates = rows(root/"detachment"/(model+".csv"),key)
    material = rows(out/model/"material.csv",key)
    # Separate the forcing label from the numeric fields.
    f = out/model/"response.csv"
    results = {}
    with f.open() as stream:
        for row in csv.DictReader(stream):
            forcing = row.pop("forcing")
            r = {k:float(v) for k,v in row.items()}
            k = r["step"],r["zone"],forcing,r["n"]
            if k in results or not all(map(math.isfinite,r.values())):
                raise ValueError("Invalid finite response")
            # Check all species contributions, including pressure work.
            terms = [material[k[:2]]["cp0"]]+[r[name] for name in ("hp","latent","hep","hepp","dp","hd")]
            if abs(math.fsum(terms)-r["cp"])>4*sys.float_info.epsilon*math.fsum(map(abs,terms)):
                raise ValueError("Species contributions differ from enthalpy derivative")
            results[k] = r
    if material.keys()!=rates.keys() or rates.keys()!=anchor.keys() or len(results)!=6*len(rates):
        raise ValueError("Unmatched cloud histories")
    for (step,zone),m in sorted(material.items()):
        a,s = anchor[step,zone],rates[step,zone]
        if (any(m[k]!=s[k] for k in ("T","rho","x2")) or m["omega"]!=a["omega"] or
            m["cp_frozen"]!=a["cp_frozen"] or m["cp0"]<=0 or
            not math.isclose(m["dx"],2*s["net"]/s["nHt"],rel_tol=5e-16)):
            raise ValueError("Different material state")
        if model=="original" and (m["cp"]!=a["cp"] or m["dx"]!=a["dx"]):
            raise ValueError("Changed periodic response")
        for forcing in ("constant","ramp"):
            x,y,z = [results[step,zone,forcing,n] for n in (1,2,4)]
            scale = max(m["cp0"],abs(z["cp"]))
            yield dict(model=model,step=int(step),zone=int(zone),forcing=forcing,
                       T=m["T"],time_s=m["time_s"],periodic=m["cp"],frozen=m["cp0"],
                       finite=z["cp"],delta=z["delta"],h2=z["h2"],latent=z["latent"],
                       relative_to_frozen=z["cp"]/m["cp0"]-1,
                       e12=abs(y["cp"]-x["cp"])/scale,e24=abs(z["cp"]-y["cp"])/scale,
                       periodic_error=abs(m["cp_reduced"]-m["cp"])/max(m["cp0"],abs(m["cp"])),
                       frozen_error=abs(m["cp0"]-m["cp_frozen"])/m["cp0"])


if __name__=="__main__":
    root,out = map(Path,sys.argv[1:])
    result = [r for model in ("original","paired") for r in checked(root,out,model)]
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
