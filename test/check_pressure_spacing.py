"""Check the cloud pressure forces and group them into radial force moments.

Pass the saved pressure CSV and the three segment roots, in driver order.
"""
import csv
import itertools
import math
from pathlib import Path
import struct
import sys

from force_window import moment_ratios, saved_frames


def check(source,roots):
    with source.open() as f:
        groups = itertools.groupby(csv.DictReader(f),lambda r:(r["case"],int(r["step"])))
        for (case,last),root in zip((("angular",87),("checked",185),("original",190)),roots,strict=True):
            for step,_,frame in saved_frames(root,65,last):
                key,rows = next(groups)
                block = [{k:float(x) for k,x in r.items() if k!="case"} for r in rows]
                if key!=(case,step) or [r["j"] for r in block]!=list(range(1,32)):
                    raise ValueError("Wrong pressure sample order")
                weights = []
                spacings = []
                for i,r in enumerate(block):
                    def packed(x):
                        return struct.pack("<f",x)
                    if packed(r["pressure"])!=packed(frame["mom_pressure"][i]):
                        raise ValueError(f"Pressure mismatch at {key} shell {i+1}")
                    p = max(r["p"],r["q"])
                    area = 4*math.pi*r["r"]**2
                    if not (p>0 and r["dual"]>0 and r["spacing"]==area*math.ulp(p)/r["dual"]):
                        raise ValueError("Invalid pressure spacing")
                    if i and (r["p"]!=block[i-1]["q"] or r["r"]<=block[i-1]["r"]):
                        raise ValueError("Inconsistent neighbouring shell")
                    g = -frame["mom_gravity"][i]
                    if not g>0:
                        raise ValueError("Expected inward gravity")
                    weights.append(r["dual"]*r["r"])
                    spacings.append(weights[-1]*r["spacing"])
                    if i+1 in (1,16,31):
                        gravity,moment = moment_ratios(frame,weights)
                        yield dict(case=case,run={"angular":92,"checked":None,"original":88}[case],
                            step=step,face=i+1,r_cm=r["r"],ulp_over_g=r["spacing"]/g,
                            precision_over_g=area*math.ulp(1.)*p/r["dual"]/g,
                            pressure_over_g=r["pressure"]/g,net_over_g=frame["mom_net"][i]/g,
                            moment_ulp=math.fsum(spacings)/gravity,moment_pressure=moment["pressure"],
                            moment_net=moment["net"],closure=moment["closure"])
        if next(groups,None) is not None:
            raise ValueError("Unmatched pressure rows")


if __name__=="__main__":
    result = list(check(Path(sys.argv[1]),map(Path,sys.argv[2:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
