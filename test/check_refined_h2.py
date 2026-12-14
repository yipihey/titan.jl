"""Compare repeated central H₂ row evaluations with integrated fluxes."""
import csv
import math
from pathlib import Path
import sys

from check_cloud_convection import read as read_rows, tracer_balance


def check(folder, stage_file):
    stages = iter(read_rows(stage_file))
    flow = read_rows(folder/"convection.csv")
    for ref in read_rows(folder/"resolution.csv"):
        seq = [r for r in flow if r["bins"]==ref["bins"]]
        assert len(seq)==int(ref["accepted"])
        budget = tracer_balance(seq)
        x0 = float(seq[0]["initial_x"])
        final = float(seq[-1]["final_g"])
        contributions = []
        for i,r in enumerate(seq,1):
            for theta,stage in ((0.5,"tr"),(1.,"end")):
                row = next(stages)
                assert (row["step"],row["bins"],int(row["i"]),float(row["theta"])) == (
                    ref["step"],ref["bins"],i,theta)
                assert float(row["chemistry"])==float(r[stage+"_chem_g_s"])
                factor = float(row["weight"])*float(row["h"])
                contributions.append(factor*(float(row["tracer"])-x0*float(row["mass"]))/final)
        residual = math.fsum(contributions)
        # Allow the different evaluation order of the TR weights,
        # storage subtraction, division and rescaling. Each stage
        # has fewer than 32 operations on fractions bounded by one
        # and on the separately accumulated source contributions.
        scale = 1+math.fsum(map(abs,contributions))+abs(budget["chemistry_x"])
        assert abs(residual-budget["closure_x"])<=32*len(contributions)*sys.float_info.epsilon*scale
        yield (ref["step"],ref["bins"],budget["delta_x"],budget["chemistry_x"],
               budget["closure_x"],residual,residual-budget["closure_x"])
    assert next(stages,None) is None


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(("step","bins","delta_x","chemistry_x","closure_x","residual_x","difference"))
    writer.writerows(check(*map(Path,sys.argv[1:])))
