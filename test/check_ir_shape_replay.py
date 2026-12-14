"""Read-only reduction of prescribed-time coupled trials from checkpoint 259."""
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        for raw in csv.DictReader(stream):
            row = {k:float(v) for k,v in raw.items() if k!="method"}
            if not all(map(math.isfinite,row.values())):
                raise ValueError(f"Nonfinite result in {path}")
            yield dict(row,method=raw.get("method","constant"))


def require(condition,message):
    if not condition:
        raise ValueError(message)


def summary(paths):
    ref = Path(__file__).resolve().parents[1]/"docs/verification/z19-density/surface/later/trace/ref260"
    controls = {r["bins"]:r for r in read(ref/"resolution.csv")}
    energy = {(r["bins"],r["bin"]):r for r in read(ref/"radiation.csv")}
    steps = [r for path in paths for r in read(path/"intervals.csv")]
    fields = [r for path in paths for r in read(path/"fields.csv")]
    methods = ("constant","shape","fit")
    require(len(steps)==21 and len(fields)==900,"Unexpected trial count")

    def group(table,m,n):
        return [r for r in table if r["method"]==m and r["n"]==n and r["step"]==260]

    for m in methods:
        fine = group(fields,m,4)
        for n in (1,2,4):
            time = controls[n]
            rows = group(steps,m,n)
            f = group(fields,m,n)
            require([r["i"] for r in rows]==list(range(1,n+1)),"Missing stage")
            require([r["k"] for r in f]==list(range(1,101)),"Missing shell")
            last = rows[-1]
            require(last["time"]==time["time_s"] and last["time_lo"]==time["time_lo_s"],
                    "Clock mismatch")
            require(all(r["r"]==s["r"] for r,s in zip(f,fine,strict=True)),"Moved mesh")
            for r in rows:
                e = energy[n,r["i"]]
                require(r["dt"]==e["dt_s"] and r["lowest"]>=0 and r["sweeps"]>0,
                        "Unexpected step size or radiation field")
                if m=="constant":
                    require(all(r[k]==e[k] for k in ("signed_erg","absolute_erg")),
                            "Changed control radiation ledger")
            if m=="constant":
                require(last["T_c"]==time["T"] and last["rho_c"]==time["rho"],
                        "Changed control central state")
            require(last["F33"]==f[31]["F"] and last["E32"]==f[31]["E"] and
                    last["E33"]==f[32]["E"] and last["T_c"]==f[0]["T"],"Profile mismatch")
            result = dict(method=m,n=n,gmres=sum(r["gmres"] for r in rows),
                          peak_gap=max(r["gap"] for r in rows),
                          min_intensity=min(r["lowest"] for r in rows),
                          escaped_erg=sum(r["escaped_erg"] for r in rows),
                          imbalance=sum(r["imbalance"] for r in rows),
                          absolute_erg=sum(r["absolute_erg"] for r in rows),
                          F33=last["F33"],T_c=last["T_c"],E32=last["E32"],E33=last["E33"],
                          face_error=last["F33"]/fine[31]["F"]-1)
            for k in ("T","rho","E","F","u","w","xH2","E5"):
                errors = [abs(a[k]-b[k]) for a,b in zip(f,fine,strict=True)]
                result[k+"_error"] = max(errors)/max(abs(r[k]) for r in fine)
                result[k+"_where"] = errors.index(max(errors))+1 if max(errors) else ""
            yield result


if __name__=="__main__":
    output = list(summary(list(map(Path,sys.argv[1:]))))
    writer = csv.DictWriter(sys.stdout,fieldnames=list(output[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(output)
