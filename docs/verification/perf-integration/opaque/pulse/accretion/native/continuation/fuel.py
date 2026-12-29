"""Check pre-ignition nuclear inventories and recorded power on Run 110."""
from pathlib import Path
from math import fsum, isfinite
import sys

from check_cloud_export import check, window
from graded_crossing import write

# Order from Composition.SPECIES in f441d875. Keep these independent of
# the emitted log mass fractions, which are rounded for plotting.
A = (1,2,3,4,12,14,16,20,24,28,32,36,40,44,48,52,56,54,1)
CHANNELS = ("L_pp","L_D","L_He3","L_CNO","L_3a","L_heavy")


def composition(step, data, row):
    species = [data[f"Y_nuc_{k}"] for k in range(1,len(A)+1)]
    assert len(data["Y_nuc"]) == len(A)*len(data["T"])
    assert min(data["Y_nuc"]) >= 0
    errors = [fsum([-1.,*(a*y for a,y in zip(A,zone))]) for zone in zip(*species,strict=True)]
    k = max(range(len(errors)),key=lambda j:abs(errors[j]))
    ratio = [d/p for p,d in zip(*species[:2],strict=True)]
    return dict(step=step,Tmax_K=max(data["T"]),D_H_min=min(ratio),D_H_max=max(ratio),
                He3_max=max(species[2]),max_abs_sum_AY_minus_one=abs(errors[k]),zone=k+1,
                L_D=float(row["L_D"]),L_nuc=float(row["L_nuc"]))


def audit(root, out):
    history = window(root/"diagnostics.csv",681,6118)
    first = next(s for s,r in history.items() if float(r["L_D"])>0)
    residuals=[]
    for step,r in history.items():
        components = [float(r[k]) for k in CHANNELS]
        total = float(r["L_nuc"])
        assert all(map(isfinite,[total,*components]))
        norm = fsum(map(abs,components))
        error = abs(fsum([*components,-total]))
        if not norm:
            assert not error
        residuals.append((error/norm if norm else 0,step))
    peak,where=max(residuals)
    print(f"{len(history)} frames, first L_D > 0 at {first}, max scaled power gap {peak} at {where}")
    records=[]
    for lo,hi in ((first-1,first+1),(6047,6118)):
        for step,_,data,row,_ in check(root,lo,hi):
            records.append(composition(step,data,row))
    write(out,records)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
