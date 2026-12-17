"""Check each one-spacing probe and the independently saved H₂ total."""
import csv
import math
from pathlib import Path
import struct
import sys

from cloud_rate_precision import report


def ordered(row,key):
    x=float(row[key])
    return [math.nextafter(x,-math.inf),math.nextafter(x,math.inf)]


def check(root,path):
    with path.open() as f:
        probes=iter(list(csv.DictReader(f)))
    for ref in report(root):
        sample=next(probes)
        base={k:float(sample[k]) for k in ("dt","T","x","n","dx","net")}
        if not (int(sample["step"])==ref["step"] and sample["field"]=="original" and
                int(sample["direction"])==0 and base["T"]==ref["T_K"] and base["x"]==ref["xH2"]
                and base["dt"]==ref["dt_s"] and base["n"]>0 and .5*base["n"]*base["dx"]==base["net"]):
            raise ValueError("Mismatched baseline")
        fraction,exponent=math.frexp(base["net"])
        projected=math.ldexp(struct.unpack("<f",struct.pack("<f",fraction))[0],exponent)
        if projected!=ref["net"] or base["dt"]*(2*projected/base["n"])!=ref["frozen_chem_dx"]:
            raise ValueError("Different saved chemical source")
        result=dict(step=ref["step"],T=base["T"],x=base["x"],change=ref["dx"],
                    net=base["net"],frozen=base["dt"]*base["dx"])
        for field in ("T","x"):
            other="x" if field=="T" else "T"
            for i,target in enumerate(ordered(base,field)):
                p=next(probes)
                if not (p["step"]==sample["step"] and p["field"]==field and
                        int(p["direction"])==(-1,1)[i] and float(p[field])==target and
                        all(p[k]==sample[k] for k in (other,"dt","n")) and
                        .5*base["n"]*float(p["dx"])==float(p["net"]) and math.isfinite(float(p["net"]))):
                    raise ValueError("Incorrect one-spacing perturbation")
                result[field+("_down","_up")[i]]=float(p["dx"])*base["dt"]
        yield result
    if next(probes,None) is not None:
        raise ValueError("Trailing perturbations")


if __name__=="__main__":
    data=list(check(*map(Path,sys.argv[1:])))
    out=csv.DictWriter(sys.stdout,fieldnames=data[0],lineterminator="\n")
    out.writeheader()
    out.writerows(data)
