"""Compare two reconstructions and two clocks without changing the archived flow."""
from pathlib import Path
import math
import subprocess
import sys

from graded_inflow import (M_SUN, YEAR, R_SUN, crossing, file_digest,
                           read, table, time_mean, write)

FIELDS = ("elapsed","native","trial")


def stencils(roots,data):
    for s in table(data/"states.csv"):
        run,step = int(s["run"]),int(s["step"])
        n = 2**(run-106)
        p = roots[run-106]/"ck"/f"ck_{step:09d}.h5"
        _,_,z = read(p,precise=True,include_h2=False)
        if file_digest(p)!=s["sha"] or len(z["rho"])!=65+36*n:
            raise ValueError("Different archive")
        for face in (14,15,16,17):
            j = face*n
            u = z["u"][j]
            k = j-1 if u>=0 else j
            stencil = (3 if u>=0 else 2,u,*z["r"][k-1:k+3],*z["rho"][k-1:k+2])
            yield dict(run=run,face=face,step=step,radius=z["r"][j]/R_SUN,
                       rho=float(s["rho"]),elapsed=float(s["elapsed"]),
                       factor=-4*math.pi*z["r"][j]**2*u*YEAR/M_SUN),stencil


def average(rows,duration):
    a = crossing(rows,0.010,True,FIELDS)
    b = crossing(rows,0.013,True,FIELDS)
    if duration is not None:
        end = a["elapsed"]+duration
        if end>b["elapsed"]:
            raise ValueError("Outside common interval")
        x,y = next((x,y) for x,y in zip(rows,rows[1:]) if x["elapsed"]<end<=y["elapsed"])
        f = (end-x["elapsed"])/(y["elapsed"]-x["elapsed"])
        b = {k:x[k]+f*(y[k]-x[k]) for k in FIELDS}
    knots = [a,*(s for s in rows if a["elapsed"]<s["elapsed"]<b["elapsed"]),b]
    return dict(dt=b["elapsed"]-a["elapsed"],native=time_mean(knots,"native"),
                trial=time_mean(knots,"trial"))


def main(julia,roots,data,out):
    rows,values = zip(*stencils(roots,data))
    source = Path(__file__).resolve()
    cmd = [julia,"--project="+str(source.parents[1]),"--startup-file=no","--compiled-modules=existing",
           "-t1",str(source.with_name("spherical_inflow.jl")),"replay"]
    raw = "\n".join(",".join(map(str,v)) for v in values)
    result = subprocess.run(cmd,input=raw,text=True,stdout=subprocess.PIPE,check=True)
    ref = {(int(r["run"]),int(r["step"]),int(r["face"])):r for r in table(data/"samples.csv")}
    for row,line in zip(rows,result.stdout.splitlines(),strict=True):
        scale = row.pop("factor")
        row["native"],row["trial"] = [scale*float(x) for x in line.split(",")]
        r = ref[row["run"],row["step"],row["face"]]
        if row["radius"]!=float(r["radius"]) or not math.isclose(
                row["native"],float(r["inward"]),rel_tol=1e-14):
            raise ValueError("Different native flux")
    summary = []
    for run in (106,107,108):
        for face in (14,15,16,17):
            block = [r for r in rows if (r["run"],r["face"])==(run,face)]
            for duration in (None,7000):
                summary.append(dict(run=run,face=face,clock="elapsed" if duration else "density",
                                    **average(block,duration)))
    out.mkdir()
    write(out/"flux.csv",list(rows))
    write(out/"means.csv",summary)


if __name__=="__main__":
    main(sys.argv[1],list(map(Path,sys.argv[2:5])),Path(sys.argv[5]),Path(sys.argv[6]))
