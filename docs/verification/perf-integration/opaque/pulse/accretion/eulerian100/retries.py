"""Reproduce recorded peak curvature and locate the IR pulse at step 7215."""
import csv
import math
import sys
from pathlib import Path

from compare import rows
from profiles import checkpoint

GAMMA = 2-math.sqrt(2)
C = 2.99792458e10
LSUN = 3.828e33


def retries(root):
    _, (r, t, e) = checkpoint(root,7214,209,("r","T","E"))
    checks = [row for row in rows(root/"step_errors.csv") if row["step"] == "7215"]
    if len(checks) != 8:
        raise ValueError("incomplete attempt history")
    for n, row in enumerate(checks,1):
        k = int(row["k"])-1
        dt = float(row["dt_s"])
        a,b,c = (float(row[key]) for key in ("before","mid","after"))
        if row["family"] == "T":
            expected = t[k]
        elif row["family"] == "E" and row["component"] == "1":
            expected = e[6*k]
        else:
            raise ValueError("unexpected peak family")
        if expected != a or int(row["check"]) != n:
            raise ValueError("checkpoint or attempt mismatch")
        scale = float(row["scale"])
        mid_defect = math.log(b+scale) - ((1-GAMMA)*math.log(a+scale)+GAMMA*math.log(c+scale))
        raw = abs(mid_defect)/(3*GAMMA*float(row["rtol"]))
        peak = raw*float(row["weight"])
        if not math.isclose(peak,float(row["value"]),rel_tol=1e-10):
            raise ValueError("curvature mismatch")
        if (peak <= float(row["limit"])) != (row["accepted"]=="true"):
            raise ValueError("acceptance mismatch")
        yield [n,dt,row["family"],k+1,(r[k+1]-r[k])/C,a,b,c,raw,float(row["weight"]),peak]


def pulse(root):
    elapsed = 0.
    for step in range(7214,7219):
        _,(r,e,f,t)=checkpoint(root,step,209,("r","E","F","T"))
        if step>7214:
            elapsed += next(float(x["dt_s"]) for x in rows(root/"solver.csv")
                            if int(x["step"])==step)
        def power(j):
            return 4*math.pi*r[j]**2*f[6*j]/LSUN
        for k in range(128,134):
            yield [step,elapsed,k+1,t[k],e[6*k],power(k),power(k+1)]


if __name__=="__main__":
    root,mode=sys.argv[1:]
    writer=csv.writer(sys.stdout,lineterminator="\n")
    if mode=="retries":
        writer.writerow("check dt_s family shell dr_over_c_s before mid after raw weight weighted".split())
        writer.writerows(retries(Path(root)))
    elif mode=="pulse":
        writer.writerow("step elapsed_s shell T_K E_IR L_IR_in_solar L_IR_out_solar".split())
        writer.writerows(pulse(Path(root)))
    else:
        raise ValueError(mode)
