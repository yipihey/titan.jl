"""Check aggregated H₂ sweep powers and compare radial subdivisions.

python3 -B test/check_line_radial.py RADIAL_DIR ANGULAR_DIR > radial.csv
"""
from collections import defaultdict
import csv
import math
from pathlib import Path
import sys

from check_line_resolution import rows


def profile(group,keys):
    result={}
    for name in keys:
        values=[float(r[name]) for r in group]
        if not all(map(math.isfinite,values)):
            raise ValueError("Nonfinite profile")
        result[name]=values
    return result


def difference(a,b):
    delta=[abs(y-x) for x,y in zip(a,b,strict=True)]
    return math.fsum(delta)/math.fsum(map(abs,a)),delta.index(max(delta))+1


def audit(radial,angular):
    refs=defaultdict(list)
    for row in rows(angular/"profile.csv"):
        key=(int(row["angle"]),int(row["sampling"]))
        if key in ((1,2),(4,8)):
            refs[int(row["step"]),key].append(row)
    profiles=defaultdict(list)
    for row in rows(radial/"shells.csv"):
        profiles[int(row["step"]),int(row["parts"])].append(row)
    results={}
    for row in rows(radial/"sweeps.csv"):
        k,m=int(row["step"]),int(row["parts"])
        group=profiles.pop((k,m))
        ref=refs[k,(1,2)]
        fine=refs[k,(4,8)]
        n=len(ref)
        if (not n or len(group)!=n or len(fine)!=n or int(row["rays"])!=4*n
                or [int(r["k"]) for r in group]!=list(range(1,n+1))
                or m not in (1,2,4) or not 0<=float(row["max_dp"])<=1e-12
                or not 0<=float(row["closure"])<math.inf):
            raise ValueError("Incomplete radial solution")
        p=profile(group,("r","volume","power","loss"))
        q=profile(ref,("r_cm","volume_cm3","loss_erg_s"))
        f=profile(fine,("r_cm","loss_erg_s"))
        eps=sys.float_info.epsilon
        # Volume is factored from identical endpoints. A refined sum
        # incurs a few products per child and at most m-1 additions.
        if (q["r_cm"]!=p["r"] or f["r_cm"]!=p["r"] or
                any(x<=0 or abs(y-x)>8*m*eps*x for x,y in zip(q["volume_cm3"],p["volume"]))):
            raise ValueError("Changed physical grid")
        loss=p["loss"]
        power=p["power"]
        div=[b-a for a,b in zip([0.,*power[:-1]],power)]
        closure=math.fsum(abs(x-y) for x,y in zip(loss,div))/math.fsum(map(abs,loss))
        if (power[-1]!=float(row["escape"]) or closure>float(row["closure"])+
                8*m*eps*math.fsum(map(abs,power))/math.fsum(map(abs,loss))):
            raise ValueError("Inconsistent luminosity")
        bucket=results.setdefault(k,{})
        if m in bucket or (bucket and int(row["bins"])!=next(iter(bucket.values()))[0]):
            raise ValueError("Duplicate subdivision or changed frequency bins")
        bucket[m]=int(row["bins"]),loss,power[-1]
    if profiles or not results:
        raise ValueError("Unmatched profiles")
    for k,bucket in results.items():
        if set(bucket)!={1,2,4}:
            raise ValueError("Missing radial subdivision")
        (_,a,x),(_,b,y),(_,c,z)=[bucket[m] for m in (1,2,4)]
        base=profile(refs[k,(1,2)],("loss_erg_s","out_erg_s"))
        escape=base["out_erg_s"][-1]
        fine=[float(r["loss_erg_s"]) for r in refs[k,(4,8)]]
        gap,zone=difference(a,c)
        yield dict(step=k,frequency_at_four_rays=difference(a,fine)[0],
                   one_to_two=difference(a,b)[0],two_to_four=difference(b,c)[0],
                   one_to_four=gap,peak_change_zone=zone,escape_one_to_four=(z-x)/x,
                   escape_two_to_four=(z-y)/y,base_to_split=difference(base["loss_erg_s"],c)[0],
                   escape_base_to_split=(z-escape)/escape)


if __name__=="__main__":
    result=list(audit(*map(Path,sys.argv[1:])))
    writer=csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
