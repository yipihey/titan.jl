"""Contrast H2 radiation quadratures at fixed gas state, one axis at a time."""
from collections import defaultdict
import csv
import math
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def compare(root):
    shells = defaultdict(list)
    def key(r):
        return tuple(int(r[k]) for k in ("step","a","f"))
    for r in read(root/"shells.csv"):
        data = shells[key(r)]
        if int(r["n"])!=1 or int(r["i"])!=len(data)+1:
            raise ValueError("Require consecutive original shells")
        data.append(r)
    escape,sha = {},{}
    for r in read(root/"transfer.csv"):
        k = key(r)
        step = k[0]
        if k in escape or int(r["n"])!=1 or sha.setdefault(step,r["sha"])!=r["sha"]:
            raise ValueError("Duplicate or mixed quadratures")
        escape[k] = float(r["escape"])
        if not math.isfinite(escape[k]) or len(shells[k])*k[1]!=int(r["rays"]):
            raise ValueError("Invalid or incomplete quadrature")
    expected = {(s,a,f) for s in sha for a in (1,2,4) for f in (1,2,4)}
    if not expected or set(escape)!=expected or set(shells)!=expected:
        raise ValueError("Require the full 3 by 3 quadrature grid")
    for k in sorted(expected):
        step,a,f = k
        for axis,ref in (("frequency",(step,a,4)),("angle",(step,4,f)),("both",(step,4,4))):
            if k==ref:
                continue
            for field in ("gas_loss","continuum","loss"):
                values = [float(r[field]) for r in shells[k]]
                base = [float(r[field]) for r in shells[ref]]
                if not all(map(math.isfinite,values+base)):
                    raise ValueError("Nonfinite shell energy")
                delta = [x-y for x,y in zip(values,base,strict=True)]
                peak = max(range(len(delta)),key=lambda i:abs(delta[i]))
                scale = math.fsum(map(abs,base))
                # A bounded relative change also highlights very weak shells.
                fraction = [abs(d)/max(abs(x),abs(y)) if x or y else 0.0
                            for d,x,y in zip(delta,values,base)]
                worst = fraction.index(max(fraction))
                yield dict(step=step,a=a,f=f,axis=axis,field=field,
                           escape_shift=(escape[k]-escape[ref])/abs(escape[ref]),
                           relative_l1=math.fsum(map(abs,delta))/scale if scale else None,
                           max_shell=peak+1,delta_erg_s=delta[peak],ref_erg_s=base[peak],
                           frac_shell=worst+1,frac_change=fraction[worst],frac_ref_erg_s=base[worst],
                           sign_changes=sum((x<0<y or y<0<x) for x,y in zip(values,base)))


if __name__=="__main__":
    rows = list(compare(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
