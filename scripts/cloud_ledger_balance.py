"""Account for signed Run 56 energy errors and test the IR storage hypothesis.

Arguments are the directory containing parts.csv and cells.csv, then
the archived directory with conservation.csv and radiation_budget.csv.
All energy columns other than normalized ratios are in erg.
"""
import csv
import math
from pathlib import Path
import sys


def rows(path):
    with path.open() as stream:
        for row in csv.DictReader(stream):
            data = {k: float(v) for k,v in row.items() if v != "missing"}
            if not all(map(math.isfinite,data.values())):
                raise ValueError(f"Nonfinite record in {path}")
            yield data


def consistent(a,b,scale,count):
    # Absolute summation allowance of one ulp of the sum of
    # magnitudes per term. Covers different summation orders.
    if abs(a-b)>count*math.ulp(scale):
        raise ValueError(f"Reconstruction differs from archive: {a} versus {b}")


def account(p,cloud,c,r):
    if p["dt"]!=r["dt_s"] or p["step"]!=c["step"] or p["step"]!=r["step"]:
        raise ValueError("Unmatched interval")
    if [(x["step"],x["k"],x["g"]) for x in cloud] != [
            (p["step"],k,g) for k in range(1,101) for g in range(1,7)]:
        raise ValueError("Expect all six groups of every shell in order")
    if any((x["g"]==1) != ("angular" in x) for x in cloud):
        raise ValueError("Angular history is defined only in group 1")
    ir = [x for x in cloud if x["g"]==1]
    terms = [x[key] for x in cloud for key in ("tr","bdf")]
    radiation = math.fsum(terms)
    gross = math.fsum(map(abs,terms))
    consistent(radiation,r["signed_erg"],gross,len(terms))
    consistent(gross,r["absolute_erg"],gross,len(terms))
    consistent(terms[0]+terms[1],r["centre_group1_erg"],abs(terms[0])+abs(terms[1]),2)
    changes = [p[k] for k in ("dgas","dgrav","dkin","dturb","drad")]
    consistent(math.fsum(changes),c["dE_tot"],math.fsum(map(abs,changes)),len(changes))
    consistent(math.fsum(x["change"] for x in cloud),p["drad"],
               math.fsum(abs(x["change"]) for x in cloud),len(cloud))
    ir_rows = math.fsum(x["tr"]+x["bdf"] for x in ir)
    frozen = [x for x in ir if x["change"]==0]
    peak = max(ir,key=lambda x:abs(x["tr"]+x["bdf"]))
    rad_store = p["drad"]-math.fsum(x["tr_storage"]+x["bdf_storage"] for x in cloud)
    angular_delta = math.fsum(x["angular"]-x["change"] for x in ir)
    # With transport and exchange fixed at the solved stages, the
    # required increment is the storage term minus the full residual.
    def required(x):
        return math.fsum((x["tr_storage"], x["bdf_storage"], -x["tr"], -x["bdf"]))
    misses = [x["angular"]-required(x) for x in ir]
    frozen_spacings = [abs(required(x))/x["spacing"] for x in frozen]
    gravity = math.fsum([p["dgrav"],p["gravity_boundary"],-p["gravity"]])
    components = dict(radiation=radiation,rad_store=rad_store,
                      gas=p["gas_row"]+c["h2_held_erg"],gas_store=p["dgas"]-p["gas_storage"],
                      momentum=p["momentum"],gravity=gravity,
                      line=c["h2_escaped_erg"]-c["h2_held_erg"])
    remainder = c["imbalance"]-math.fsum(components.values())
    return dict(step=int(p["step"]),imbalance=c["imbalance"],**components,remainder=remainder,
                temporal=p["temporal"],gravity_other=gravity-p["temporal"],
                ir_rows=ir_rows,frozen_count=len(frozen),
                frozen_ir=math.fsum(x["tr"]+x["bdf"] for x in frozen),
                peak_ir_shell=int(peak["k"]),peak_ir=peak["tr"]+peak["bdf"],
                spacing=peak["spacing"],angular_delta=angular_delta,
                with_angular_storage=c["imbalance"]+angular_delta,
                angular_row_gap=math.fsum(misses),angular_row_abs=math.fsum(map(abs,misses)),
                frozen_max_spacings=max(frozen_spacings, default=0.),
                frozen_over_half=sum(width>0.5 for width in frozen_spacings))


def audit(folder,ref):
    by_step = lambda name: {r["step"]:r for r in rows(ref/name)}
    budget = by_step("conservation.csv")
    rad = by_step("radiation_budget.csv")
    cells = list(rows(folder/"cells.csv"))
    parts = list(rows(folder/"parts.csv"))
    if not parts or len(cells)!=600*len(parts) or len({p["step"] for p in parts})!=len(parts):
        raise ValueError("Missing or duplicated intervals")
    for i,p in enumerate(parts):
        k = p["step"]
        yield account(p,cells[600*i:600*(i+1)],budget[k],rad[k])


if __name__ == "__main__":
    result = list(audit(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    out.writeheader()
    out.writerows(result)
