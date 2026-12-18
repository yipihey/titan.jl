"""Decompose the local IR row on mixed faces without changing the stored solution."""
from pathlib import Path
from itertools import groupby
import math
import sys

from check_ir_coupled import C_LIGHT, fields, save, shell_volume
from verification_csv import rows
from cloud_ir_profile import weights


def measure(series, checked):
    shells = rows(checked/"mixed.csv")
    steps = {int(r["step"]): r for r in rows(series/"steps.csv")}
    stages = {(int(r["step"]),int(r["stage"])):r for r in rows(checked/"intervals.csv")}
    assert shells and stages
    for step, group in groupby(shells, lambda r:int(r["step"])):
        data = fields(series/f"step-{step}.h5",mixed=True)
        for i, cells in groupby(group,lambda r:int(r["stage"])):
            f = {k[2:]:x for k,x in data.items() if k.startswith(f"{i}/")}
            terms = []
            signs = []
            for cell in cells:
                k = int(cell["zone"])-1
                V = shell_volume(data["r"][k],data["r"][k+1])
                total = f["bath"]+f["energy"][k]
                mean = f["bath"]+f["average"][k]
                tau = f["h"]*(f["χ"][k]-f["scatter"][k])
                assert total>0 and mean>0 and tau==float(cell["tau"]) and V==float(cell["volume"])
                w,v = weights(tau)
                raw = f["h"]/C_LIGHT*f["residual"][k]
                err = raw/(V*total)
                assert err==float(cell["residual"])
                signs.append(raw)
                # F is the integrated extra convergence of face power per volume.
                # With the recorded gas and face powers fixed the exact solution
                # has terminal shift w F and mean change v F. w + tau v = 1.
                F = float(cell["forcing"])
                shift = (f["shift"][k]-w*F)/total
                absorption = tau*((f["change"][k]-v*F)/total)
                storage = float(cell["added"])
                scatter = float(cell["scatter"])
                remainder = math.fsum([err,-storage,-scatter,-shift,-absorption])
                terms.append(dict(zone=k+1,tau=tau,residual=err,storage=storage,
                                  scatter=scatter,shift=shift,absorption=absorption,
                                  remainder=remainder,mean_error=float(cell["mean_error"]),
                                  frozen_correction=-w*err))
            peak = max(terms,key=lambda r:abs(r["residual"]))
            stage = stages[step,i]
            assert abs(peak["residual"])<=float(stage["residual"])
            # Keep a separate magnitude estimate. Cancellation between shells
            # or with the paired gas row can hide errors in signed totals.
            scale = float(steps[step]["escaped_erg"])
            assert scale>0
            yield dict(step=step,stage=i,**peak,all_zones_max=float(stage["residual"]),
                       mixed_signed_erg=math.fsum(signs),mixed_abs_erg=math.fsum(map(abs,signs)),
                       mixed_abs_over_escape=math.fsum(map(abs,signs))/scale)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SERIES CHECKED NEW_CSV")
    series,checked,out = map(Path,sys.argv[1:])
    if out.exists():
        raise FileExistsError(out)
    save(out,list(measure(series,checked)))
