"""Check the fixed-state convection decomposition and compare feedback probes."""
import csv
import math
from pathlib import Path
import sys


def rows(path, keys):
    result = {}
    with path.open() as f:
        for row in csv.DictReader(f):
            item = {k:v if k in ("mode","background") else float(v) for k,v in row.items()}
            if not all(math.isfinite(v) for v in item.values() if isinstance(v,float)):
                raise ValueError("Nonfinite diagnostic")
            key = tuple(item[name] for name in keys)
            if key in result:
                raise ValueError("Repeated diagnostic")
            result[key] = item
    return result


def check(root,trial):
    faces = rows(root/"faces.csv",["step","zone"])
    states = rows(root/"response.csv",["step","zone"])
    transfer = rows(trial/"transfer.csv",["step","mode","background"])
    chem = rows(trial/"chemistry.csv",["step","zone"])
    feedback = rows(trial/"feedback.csv",["step","mode","h"])
    modes = ("full","lte_frozen","gas","gas_dyn","gas_frozen")
    steps = sorted(step for step,k in faces if k==83)
    if len(transfer)!=10*len(steps) or len(chem)!=2*len(steps) or len(feedback)!=len(transfer):
        raise ValueError("Incomplete controls")
    for step in steps:
        f = faces[step,83]
        for k in (83,84):
            s,q = states[step,k],chem[step,k]
            if q["omega"]!=s["omega"] or q["cp"]!=s["check_gas_cp"]:
                raise ValueError("Changed gas-only response")
        a = transfer[step,"full","evolved"]
        b = transfer[step,"gas","evolved"]
        # Match face_area's left-to-right product for a bitwise comparison.
        radius = f["r_cm"]
        if f["flux"]!=a["flux"] or 4*math.pi*radius*radius*b["flux"]!=f["gas_power"]:
            raise ValueError("Changed reference flux")
        for mode in modes:
            worst = 0.
            for base in ("evolved","material"):
                r = transfer[step,mode,base]
                error = abs(r["drive"]-r["loss"]-r["flux"])
                scale = abs(r["drive"])+abs(r["loss"])
                worst = max(worst,error/scale)
            lo,hi = [feedback[step,mode,2.**-n] for n in (12,13)]
            for d in lo,hi:
                if d["receiver"]-d["donor"]!=d["rate"]:
                    raise ValueError("Inconsistent pair response")
            scale = max(abs(d["receiver"])+abs(d["donor"]) for d in (lo,hi))
            yield dict(step=int(step),mode=mode,flux_error=worst,rate=hi["rate"],
                       probe_error=abs(lo["rate"]-hi["rate"])/scale,
                       same_sign=(lo["rate"]*hi["rate"]>0),
                       turnover_s=1/chem[step,84]["omega"],
                       chemical_s=abs(chem[step,84]["x2"]/chem[step,84]["dx"]))


if __name__=="__main__":
    entries = list(check(*map(Path,sys.argv[1:])))
    out = csv.DictWriter(sys.stdout,fieldnames=entries[0],lineterminator="\n")
    out.writeheader()
    out.writerows(entries)
