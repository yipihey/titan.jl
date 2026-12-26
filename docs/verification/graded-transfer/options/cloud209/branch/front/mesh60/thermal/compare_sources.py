"""Compare central endpoint rates at first rising density crossings."""
from math import isfinite, log10
from pathlib import Path
import sys

from force_window import frames_for_steps, measure
from graded_crossing import write
from graded_timestep import read


def combine(root, source):
    rows = read(source)
    start,stop = int(rows[0]["step"]),int(rows[-1]["step"])
    for row,(f,step) in zip(rows,frames_for_steps(root,start,stop),strict=True):
        d = {k:float(v) for k,v in row.items()}
        # Explorer's perf.csv records these two fields to eight significant figures.
        if (row["step"]!=step["step"] or float(format(d["rho"],".8g"))!=float(step["rho_c"])
                or float(format(d["T"],".8g"))!=float(step["T_c"])):
            raise ValueError("Different central state")
        for key in ("xHD","xH2"):
            if abs(d[key]-f[key][0])>2**-24*abs(d[key]):
                raise ValueError("Composition differs beyond Float32 rounding")
        h = f["logrho"][0]+log10(0.5)
        k = next(i for i,x in enumerate(f["logrho"]) if x<h)
        r = f["logr"]
        alpha = (h-f["logrho"][k-1])/(f["logrho"][k]-f["logrho"][k-1])
        half = 10**(r[k-1]+alpha*(r[k]-r[k-1]))
        # Width of one local radial grid interval at the half-density contour.
        width = 10**f["logr_o"][k]-10**f["logr_o"][k-1]
        force = measure(f,step,0.5)
        d.update(logn=log10(d["rho"]/1.6735575e-24),h2=f["h2_line_net"][0],
                 conv=f["cv_heat"][0]*d["rho"],half_rsun=half,width_fraction=width/half,
                 pressure_support=force["pressure"],net_force=force["net"])
        if not all(map(isfinite,d.values())):
            raise ValueError("Nonfinite sample")
        yield d


def crossings(root, source, n):
    rows = list(combine(root,source))
    for index in range(10,19):
        level = index/2
        a,b = next((a,b) for a,b in zip(rows,rows[1:]) if a["logn"]<level<=b["logn"])
        w = (level-a["logn"])/(b["logn"]-a["logn"])
        result = {key:(1-w)*a[key]+w*b[key] for key in a if key not in ("step","logn")}
        yield dict(n=n,logn=level,upper_step=int(b["step"]),**result)


if __name__=="__main__":
    folder,*roots = map(Path,sys.argv[1:])
    write(folder/"comparison.csv",[row for n,root in zip((209,104,100,60),roots,strict=True)
                                   for row in crossings(root,folder/f"rates{n}.csv",n)])
