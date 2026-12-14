"""Check the D1 thermal scans and compare the native stencil with its predicted leading error."""
import csv
from itertools import product
import math
from pathlib import Path
import sys
from derivative_probes import FRONT, NODES, PHASES, worst

STEPS = (0.16,0.08,0.04,0.02,*FRONT)
# For log P(t) the fourth-order term is (21/8) sign(t) t^4.
# Apply each centered stencil to sign(t) t^4.
WEIGHTS = {"fd5":((8,-1),12), "fd7":((45,-9,1),60), "fd9":((672,-168,32,-3),840)}


def prediction(method):
    weights,den = WEIGHTS[method]
    return 21/8 * 2*sum(w*j**4 for j,w in enumerate(weights,1))/den


def extrapolate(fine,coarse):
    # The first three symmetric differences at h, 2h, 4h suffice.
    # The automatic derivative is used only to assess the result.
    return fine+(fine-coarse)/7


def summarize(stream):
    table,detail = [],[]
    for tdc,phase in product((0,1),(*PHASES,math.pi/4,-math.pi/4)):
        ref={}
        for curve in ("native","exponential","rational"):
            samples={j:{} for j in NODES}
            previous={}
            for h,j in product(STEPS,NODES):
                row=next(stream,None)
                if not row or row.pop("curve")!=curve:
                    raise ValueError("Incomplete or out-of-order coordinate scan")
                r={k:float(v) for k,v in row.items()}
                if not all(map(math.isfinite,r.values())) or r["scale"]<=0:
                    raise ValueError("Invalid derivative sample")
                if (r["tdc"],r["phase"],r["h"],r["node"])!=(tdc,phase,h,j):
                    raise ValueError("Mismatched stencil")
                state=tuple(r[k] for k in ("base","ad","quartic","scale"))
                if ref.setdefault(j,state)!=state:
                    raise ValueError("Changed base state or automatic derivative")
                errors={}
                if h in STEPS[1:5] and curve=="native":
                    f=extrapolate(r["fd5"],previous[j])
                    errors["extrapolated"]=(f-r["ad"])/max(abs(f),abs(r["ad"]),r["scale"])
                previous[j]=r["fd5"]
                for method in WEIGHTS:
                    delta=r[method]-r["ad"]
                    norm=max(abs(r["ad"]),abs(r[method]),r["scale"])
                    errors[method]=delta/norm
                    if j==15 and phase==0 and not tdc:
                        predicted=prediction(method)*h**3*r["quartic"]/norm if curve=="native" else 0.
                        detail.append(dict(curve=curve,h=h,node=j,method=method,
                                           error=delta/norm,predicted=predicted))
                samples[j][h]=errors
            for ladder,method in product((FRONT,STEPS),WEIGHTS):
                table.append(dict(tdc=tdc,phase=phase,curve=curve,max_h=ladder[0],
                                  **worst(samples,method,ladder)))
            if curve=="native":
                table.append(dict(tdc=tdc,phase=phase,curve=curve,max_h=STEPS[0],
                                  **worst(samples,"extrapolated",STEPS[1:5])))
    if next(stream,None) is not None:
        raise ValueError("Unexpected additional samples")
    return table,detail


if __name__=="__main__":
    source,out=map(Path,sys.argv[1:])
    with source.open() as stream:
        tables=summarize(csv.DictReader(stream))
    out.mkdir()
    for name,rows in zip(("summary","node15"),tables,strict=True):
        with (out/(name+".csv")).open("w") as stream:
            writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
