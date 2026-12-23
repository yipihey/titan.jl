"""Cross-check frozen column screens with the archived endpoint luminosities."""
import csv
from math import fsum, isclose, isfinite
from pathlib import Path
import sys

from cloud_prefix import file_digest
from graded_crossing import write

STEPS = (1,250,399,494,526,600)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def summarize(root,records):
    stages = read(root/"h2_stages.csv")
    lines = read(records/"lines.csv")
    rays = read(records/"rays.csv")
    if len(lines)!=231*len(STEPS) or len(rays)!=3*len(STEPS):
        raise ValueError("Incomplete column study")
    for step in STEPS:
        selected = [r for r in lines if int(r["step"])==step]
        sha = file_digest(root/"ck"/f"ck_{step:09d}.h5")
        if ([int(r["i"]) for r in selected]!=list(range(1,232))
            or any(r["sha"]!=sha or r["column"]!=selected[0]["column"] for r in selected)):
            raise ValueError("Changed line table or checkpoint")
        escaped, = (float(r["escaped_erg_s"]) for r in stages
                    if r["stage"]=="endpoint" and int(r["step"])==step)
        def total(key):
            return fsum(float(r[key]) for r in selected)
        for cut in (1e-6,1e-4,1e-2):
            p, = (r for r in rays if int(r["step"])==step and float(r["cut"])==cut)
            scale = float(p["absolute_gas"])
            # Independent sums change order across rays, transitions and shells.
            if (not all(isfinite(float(x)) for x in p.values()) or not scale>0
                or float(p["discrepancy"])>1e-12
                or not isclose(total("net"),float(p["net"]),abs_tol=1e-12*scale,rel_tol=0)
                or abs(total("net")-float(p["absorbed"])-escaped)>1e-12*scale):
                raise ValueError("Changed energy budget")
            yield dict(**p,sha=sha,column=selected[0]["column"],escaped=escaped,
                       column_lines=sum(float(r["bound"])<cut for r in selected),
                       population_lines=sum(float(r["tau"])<cut for r in selected),
                       spontaneous_error=total("thin_error")/scale,cmb_error=total("cmb_error")/scale)


if __name__=="__main__":
    root,records,dest = map(Path,sys.argv[1:])
    write(dest,list(summarize(root,records)))
