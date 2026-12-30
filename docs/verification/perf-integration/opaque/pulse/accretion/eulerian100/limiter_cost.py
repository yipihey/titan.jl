"""Attribute accepted-step runtime by peak error and location, retaining retries."""
import csv
from collections import Counter, defaultdict
from math import isfinite
from pathlib import Path
from statistics import median
import sys

from compare import rows

NAMES = {("x","1"): "H+", ("x","2"): "H2", ("x","3"): "He+",
         ("E","1"): "IR", ("E","2"): "optical"}


def label(p):
    key = p["family"],p["component"]
    return NAMES.get(key, key[0] if key[1]=="0" else "".join(key))


def steps(root, coarse):
    if coarse:
        stream = rows(root/"steps_eulerian.csv")
        fields = "M_star_Msun err_est rejN rejE"
    else:
        stream = rows(root/"solver.csv")
        fields = "M_surface error_estimate rejected_newton rejected_error"
        diag = {int(float(r["step"])):r for r in rows(root/"diagnostics.csv")}
        peaks = rows(root/"step_errors.csv")
    mass, err, rn, re = fields.split()
    last = None
    for s in stream:
        i = int(s["step"])
        if last is not None and i != last+1:
            raise ValueError("step gap")
        last = i
        dt, wall, error = (float(s[key]) for key in ("dt_s","wall_s",err))
        if s["mode"]!="trbdf2" or not all(isfinite(x) and x>0 for x in (dt,wall,error)):
            raise ValueError(f"invalid timing or mode at {i}")
        rejected = []
        if coarse:
            m, name, offset = float(s[mass]), "unknown", None
        else:
            for _ in range(int(s[re])):
                attempt = next(peaks,None)
                if attempt is None or int(attempt["step"])!=i or attempt["accepted"]!="false":
                    raise ValueError(f"unmatched retry at {i}")
                rejected.append(label(attempt))
            p = next(peaks, None)
            d = diag[i]
            if (p is None or p["accepted"]!="true" or int(p["step"])!=i or float(p["dt_s"])!=dt
                or float(d["dt_s"])!=dt or float(p["value"])!=error):
                raise ValueError(f"unmatched accepted peak at {i}")
            m = float(d[mass])
            name = label(p)
            offset = int(p["k"])-int(float(d["j_surface"]))
        yield m, (name,offset,dt,wall,error,int(s[rn]),int(s[re]),rejected)


def attribution(stream, bounds):
    stream = iter(stream)
    for i, bound in enumerate(bounds):
        window = []
        for m, row in stream:
            window.append(row)
            if m >= bound:
                break
        else:
            raise ValueError(f"missing crossing at {bound}")
        if i == 0:
            if len(window)==1:
                raise ValueError("missing lower bracket")
            continue
        groups = defaultdict(list)
        for row in window:
            groups[row[0]].append(row)
        total = sum(r[3] for r in window)
        if "unknown" in groups:
            groups.clear()  # Only the aggregate error was logged.
        for name, group in [("all",window), *sorted(groups.items())]:
            _,offset,dt,wall,error,rn,re,retries = zip(*group)
            pos = ("","","") if None in offset or name=="all" else (min(offset),median(offset),max(offset))
            reasons = Counter(reason for attempts in retries for reason in attempts)
            yield [bounds[i-1],bound,name,len(group),sum(wall)/3600,sum(wall)/total,
                   sum(dt)/86400,median(dt),median(error),sum(rn),sum(re),*pos,
                   " ".join(f"{k}={v}" for k,v in sorted(reasons.items()))]


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("nz low_Msun high_Msun peak count wall_h wall_fraction days median_dt_s median_error rejected_N rejected_E min_offset median_offset max_offset rejected_peaks".split())
    for n,path in zip((100,209),sys.argv[1:],strict=True):
        for line in attribution(steps(Path(path),n==100),(.01,.1,.4,.44)):
            writer.writerow([n,*[f"{v:.8g}" if isinstance(v,float) else v for v in line]])
