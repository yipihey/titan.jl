"""Measure Run 108 force compensation and screen alternative uniform core widths."""
import csv
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_forces import snapshot
from compare_line_profiles import write_table
from graded_force_rate import rates, response, transport_response


def measured(s,step,face):
    r = s.state["r"][face]
    f = rates(s,face)
    transport = f["advection"]+f["correction"]
    homologous = -f["u"]**2/r
    # Hold all other forces fixed and infer the pressure needed for the
    # same fixed-face acceleration with exactly linear velocity transport.
    return dict(step=step,face=face,r_cm=r,u_over_r=f["u"]/r,
                rate_over_r=f["velocity_rate"]/r,pressure=f["pressure"],
                gravity=f["gravity"],transport=transport,homologous=homologous,
                measured_B=transport/homologous,
                support=f["pressure"]/-f["gravity"],
                inferred_support=(f["pressure"]+transport-homologous)/-f["gravity"])


def screen(r):
    # Nearest number of equal radial cells whose width matches the first
    # logarithmic shell. Keep every original logarithmic face unchanged.
    radius = r[4]
    count = round(radius/(r[5]-radius))
    for n in (4,count-1,count,count+1):
        grid = [radius*(i/n) for i in range(n)]+r[4:]
        for j in range(1,n+2):
            yield dict(core=n,nz=len(grid)-1,face=j,r_cm=grid[j],
                       width_ratio=(grid[j+1]-grid[j])/(grid[j]-grid[j-1]),
                       A=response(*grid[j-1:j+2]),B=transport_response(grid,j))


def audit(root,core):
    rows,grid = [],None
    with core.open() as stream:
        for rec in csv.DictReader(stream):
            if rec["nz"]!="209":
                continue
            for side in ("left","right"):
                step = int(rec[side])
                s = snapshot(root,step)
                if file_digest(root/"ck"/f"ck_{step:09d}.h5")!=rec[side+"_sha"]:
                    raise ValueError("Checkpoint digest mismatch")
                r = s.state["r"]
                if r[4]!=float(rec["r_cm"]) or (grid is not None and grid!=r):
                    raise ValueError("Different core")
                grid = r
                rows.extend(measured(s,step,j) for j in range(1,7))
    if grid is None:
        raise ValueError("Missing Run 108")
    return rows,list(screen(grid))


if __name__=="__main__":
    root,core,out = map(Path,sys.argv[1:])
    records,designs = audit(root,core)
    out.mkdir()
    for name,rows in (("measured",records),("spacing",designs)):
        with (out/(name+".csv")).open("x") as f:
            write_table(f,rows)
