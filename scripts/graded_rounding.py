"""Check localized EOS probes against archived energy and mass equations."""
import csv
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from graded_ledger import read as numeric, key
from graded_timestep import read


def audit(folder):
    stages = read(folder/"responses.csv")
    trials = read(folder/"zones.csv")
    cells = [s for s in numeric(folder.parent/"shells.csv") if s["k"]>=92]
    terms = numeric(folder.parent/"terms.csv")
    if len(stages)!=2*len(terms) or len(trials)!=2*len(cells) or len(cells)!=10*len(terms):
        raise ValueError("Incomplete response history")
    def interval(r):
        return tuple(map(int,key(r)))
    for n in (1,2,4):
        for mode in ("endpoint","combined"):
            count = changed = 0
            errors,mass,orig,new,pred = [],[],[],[],[]
            for i,s in enumerate(stages):
                if int(s["bins"])!=n or s["mode"]!=mode:
                    continue
                count += 1
                t = terms[i//2]
                if (interval(s)!=key(t) or float(s["imbalance"])!=t["imbalance"] or
                        s["closed"]!="true"):
                    raise ValueError("Unverified stage")
                for r,c in zip(trials[10*i:10*i+10],cells[10*(i//2):10*(i//2+1)],strict=True):
                    if (interval(r)!=key(c) or key(c)!=key(t) or r["mode"]!=mode or
                            int(r["k"])!=c["k"]):
                        raise ValueError("Shell mismatch")
                    a,b,x = (float(r[k]) for k in ("tr","baseline","actual"))
                    old = [c["mid"],c["endpoint"],c["radiation"]]
                    # Two stage scalings and a radiation sum use different rounding orders.
                    if abs(fsum([a,b,*(-v for v in old)]))>8*ulp(fsum(map(abs,old))):
                        raise ValueError("Prior energy mismatch")
                    choices = [(0,0.),(-c["nd"],c["down"]),(c["nu"],c["up"])]
                    target = a+b if mode=="combined" else b
                    best = min(choices,key=lambda p:abs(target+p[1]))
                    if best!=(int(r["offset"]),float(r["jump"])):
                        raise ValueError("Wrong EOS probe")
                    changed += best[0]!=0
                    orig.append(a+b)
                    new.append(a+x)
                    pred.append(abs(best[1]))
                    errors.append(abs(fsum((x,-b,-best[1]))))
                    mass.append(abs(c["e"])*(abs(float(r["mtr"]))+abs(float(r["mend"]))))
            if count!=2*n or not all(isfinite(v) for v in orig+new+mass+errors):
                raise ValueError("Invalid refinement")
            yield dict(bins=n,mode=mode,changed=changed,initial=fsum(orig),trial=fsum(new),
                       gross=fsum(map(abs,orig)),trial_gross=fsum(map(abs,new)),
                       predicted_abs=fsum(pred),response_error=fsum(errors),mass_scale=fsum(mass))


if __name__=="__main__":
    rows = list(audit(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
