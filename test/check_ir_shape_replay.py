"""Read-only reduction of prescribed-time coupled trials from checkpoint 259."""
import csv
import math
from pathlib import Path
import sys


def read(path,columns=None):
    with path.open() as stream:
        for raw in csv.DictReader(stream):
            row = {k:float(raw[k]) for k in columns or raw if k!="method"}
            if not all(map(math.isfinite,row.values())):
                raise ValueError(f"Nonfinite result in {path}")
            yield dict(row,method=raw.get("method","constant"))


def require(condition,message):
    if not condition:
        raise ValueError(message)


def summary(paths):
    ref = Path(__file__).resolve().parents[1]/"docs/verification/z19-density/surface/later/trace/window"
    # These windows accumulated identical binary substeps. A separate
    # experiment based on 3*dt/4 rounded its last two durations differently.
    columns = ("step","time_s","time_lo_s","centre_K","centre_rho","escaped_erg","imbalance")
    controls,energy = {},{}
    for n in (1,2,4):
        folder = ref/f"b{n}"
        controls[n] = list(read(folder/"sequence.csv",columns))[:n]
        energy[n] = list(read(folder/"radiation.csv"))[:n]
    steps = [r for path in paths for r in read(path/"intervals.csv")]
    fields = [r for path in paths for r in read(path/"fields.csv")]
    methods = ("constant","shape","fit")
    require(len(steps)==21 and len(fields)==900,"Unexpected trial count")

    def group(table,m,n):
        return [r for r in table if r["method"]==m and r["n"]==n and r["step"]==260]

    for m in methods:
        fine = group(fields,m,4)
        for n in (1,2,4):
            rows = group(steps,m,n)
            f = group(fields,m,n)
            require([r["i"] for r in rows]==list(range(1,n+1)),"Missing stage")
            require([r["k"] for r in f]==list(range(1,101)),"Missing shell")
            last = rows[-1]
            require(all(r["r"]==s["r"] for r,s in zip(f,fine,strict=True)),"Moved mesh")
            for r,time,e in zip(rows,controls[n],energy[n],strict=True):
                require(r["time"]==time["time_s"] and r["time_lo"]==time["time_lo_s"] and
                        time["step"]==e["step"]==259+r["i"],"Clock mismatch")
                require(r["dt"]==e["dt_s"] and r["lowest"]>=0 and r["sweeps"]>0,
                        "Unexpected step size or radiation field")
                if m=="constant":
                    require(all(r[k]==e[k] for k in ("signed_erg","absolute_erg")),
                            "Changed control radiation ledger")
                    require(r["T_c"]==time["centre_K"] and r["rho_c"]==time["centre_rho"] and
                            r["escaped_erg"]==time["escaped_erg"] and r["imbalance"]==time["imbalance"],
                            "Changed control central state or energy ledger")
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
