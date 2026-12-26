"""Compare H2 quadratures on a single matched TR-BDF2 interval."""
import csv
import math
from pathlib import Path
import sys

GRIDS = {"cold":(1,2),"coarse":(1,1),"split":(2,1),"angle":(2,2),
         "frequency":(1,4),"fine":(4,2),"control":(1,2)}


def compare(root):
    with (root/"inputs.csv").open() as stream:
        inputs, = csv.DictReader(stream)

    def load(name,points=("",),zones=1):
        result = {}
        with (root/(name+".csv")).open() as stream:
            for row in csv.DictReader(stream):
                if row["step"]!=inputs["step"]:
                    raise ValueError("Mixed intervals")
                key = (row["label"],row.get("point",""),int(row.get("i",1)))
                if key in result:
                    raise ValueError(f"Duplicate {name} entry")
                result[key] = row
        if set(result)!={(l,p,i) for l in GRIDS for p in points for i in range(1,zones+1)}:
            raise ValueError(f"Incomplete {name} data")
        return result

    ctrl,work,states = map(load,("controller","work","states"))
    points = ("midpoint","endpoint")
    stages = load("stages",points)
    n = sum(1 for r in read_profile(root) if r["label"]=="cold" and r["point"]=="endpoint")
    if n==0:
        raise ValueError("Missing endpoint")
    profiles = load("profile",points,n)
    def value(rows,label,k,point="",i=1):
        v = float(rows[label,point,i][k])
        if not math.isfinite(v):
            raise ValueError(f"Nonfinite {k}")
        return v
    for label,grid in GRIDS.items():
        k = (label,"",1)
        if (work[k]["matched"]!="true" or work[k]["dt_used"]!=work["control","",1]["dt_used"]
                or (int(ctrl[k]["a"]),int(ctrl[k]["f"]))!=grid
                or int(ctrl[k]["sweeps"])!=int(work[k]["transfers"]) or int(ctrl[k]["sweeps"])<=0):
            raise ValueError("Unmatched grid or interval")
        if label!="cold" and value(work,label,"compile_s")!=0:
            raise ValueError("Compilation during timing")
        for p in points:
            for field in ("relative","thermal"):
                value(stages,label,field,p)
        if label=="cold":
            continue
        for ref in ("control","fine"):
            if label==ref:
                continue
            for point in points:
                result = dict(step=inputs["step"],label=label,reference=ref,point=point)
                for field in ("T","rho","xH2"):
                    baseline = [value(profiles,ref,field,point,i) for i in range(1,n+1)]
                    delta = [value(profiles,label,field,point,i)-b for i,b in enumerate(baseline,1)]
                    peak = max(range(n),key=lambda i:abs(delta[i]))
                    result[field+"_central_delta"] = delta[0]
                    result[field+"_max_abs"] = abs(delta[peak])
                    result[field+"_shell"] = peak+1
                for table,field in ((ctrl,"dt_next"),(states,"escaped_erg"),(work,"wall_s")):
                    result[field+"_shift"] = value(table,label,field)/value(table,ref,field)-1
                yield result


def read_profile(root):
    with (root/"profile.csv").open() as stream:
        yield from csv.DictReader(stream)


if __name__=="__main__":
    rows = list(compare(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
