"""Compare independent replays only when both land on the archived endpoint."""
import csv
from math import isfinite
from pathlib import Path
import sys


def records(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def load(folder,label):
    work = records(folder/"work.csv")
    if not work or len(set(r["step"] for r in work))!=len(work):
        raise ValueError("Expected unique steps")
    if any(r["label"]!=label for r in work):
        raise ValueError("Wrong replay")
    steps = [r["step"] for r in work if r["matched"]=="true"]
    for r in work:
        if r["matched"]=="true" and (r["dt_used"]!=r["dt"] or r["ok"]!="true"):
            raise ValueError("Wrong duration")
    if not steps:
        return work,{}
    ledger = records(folder/"ledger.csv")
    zones = records(folder/"zones.csv")
    if ([r["step"] for r in ledger]!=steps or
        [(r["step"],int(r["k"])) for r in zones]!=[(s,k) for s in steps for k in range(1,102)] or
        any(r["label"]!=label for r in ledger+zones)):
        raise ValueError("Incomplete endpoint profiles")
    return work,{r["step"]:(r,[z for z in zones if z["step"]==r["step"]]) for r in ledger}


def compare(control,reverse):
    work,base = load(control,"control")
    trial,other = load(reverse,"reverse")
    for a,b in zip(work,trial,strict=True):
        step = a["step"]
        if step not in base or any(a[k]!=b[k] for k in ("step","start_sha","end_sha","dt")):
            raise ValueError("Different archives or missing control")
        if step not in other:
            continue
        (u,x),(v,y) = base[step],other[step]
        for field in ("T","rho","u","H2","HD","Dp","Hp","escaped_erg","held_erg","imbalance"):
            pairs = [(u,v)] if field in u else zip(x,y,strict=True)
            data = [(float(r[field]),float(t[field])) for r,t in pairs]
            if not all(isfinite(c) and isfinite(d) for c,d in data):
                raise ValueError("Nonfinite endpoint")
            relative = field in ("T","rho","escaped_erg","held_erg")
            changes = [(d-c)/c if relative else d-c for c,d in data]
            i = max(range(len(data)),key=lambda j:abs(changes[j]))
            yield dict(step=step,field=field,relative=int(relative),k=i+1 if len(data)>1 else 0,
                       control=data[i][0],reverse=data[i][1],change=changes[i])


if __name__=="__main__":
    rows = list(compare(*map(Path,sys.argv[1:])))
    if not rows:
        raise ValueError("No matched intervals")
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
