"""First rising central density crossings on fixed grids, using solver diagnostics."""
from pathlib import Path
from math import isfinite, pi, sqrt
from math import isclose, log10
import sys

from cloud_prefix import file_digest
from compare_cloud_states import read as checkpoint
from graded_crossing import write
from graded_timestep import read
from refinement_cost import stamp, remaining


def sample(root, d):
    i = int(float(d["step"]))
    path = root/"ck"/f"ck_{i:09d}.h5"
    _, t, s = checkpoint(path, precise=True)
    if (t != stamp(d,"time") or s["T"][0]!=float(d["T_c"])
            or not isclose(log10(s["rho"][0]/1.6735575e-24),float(d["logn_c"]),abs_tol=1e-12,rel_tol=0)):
        raise ValueError("Mismatched diagnostic")
    return i,t,s["x_chem_2"][0],file_digest(path)


def crossings(root):
    rows = read(root/"diagnostics.csv")
    for level in range(4,23):
        for a,b in zip(rows,rows[1:]):
            lo,hi = float(a["logn_c"]),float(b["logn_c"])
            if not lo<level<=hi:
                continue
            i,start,x,h1 = sample(root,a)
            j,end,y,h2 = sample(root,b)
            if j!=i+1 or not all(map(isfinite,(x,y,lo,hi))) or remaining(start,end)<=0:
                raise ValueError("Invalid rising bracket")
            f = (level-lo)/(hi-lo)
            T = (1-f)*float(a["T_c"])+f*float(b["T_c"])
            yield dict(n=int(float(a["nz"])),logn_c=level,step=j,lower_s=start[0],upper_s=end[0],
                       time_s=start[0]+(start[1]+f*remaining(start,end)),T_K=T,
                       xH2=(1-f)*x+f*y,lower_hash=h1,upper_hash=h2)
            break
        else:
            return


def normalize(roots):
    # Same gas-density convention and CGS gravitational constant as ABN02.jl.
    reference = {}
    for index,root in enumerate(roots):
        path = root/"ck"/"ck_000000000.h5"
        _,clock,state = checkpoint(path,precise=True)
        if clock!=(0.,0.) or state["r"][0]!=0.:
            raise ValueError("Expected a fresh cloud containing the origin")
        rho = state["rho"][0]
        tff = sqrt(3*pi/(32*6.67430e-8*rho))
        if index==0:
            if len(state["rho"])!=209:
                raise ValueError("First run must be the 209-zone reference")
            unit = tff
        digest = file_digest(path)
        for row in crossings(root):
            key = row["logn_c"]
            if index==0:
                reference[key] = row
            ref = reference[key]
            shift = (row["time_s"]-ref["time_s"])/unit
            lower = (row["lower_s"]-ref["upper_s"])/unit if index else 0.
            upper = (row["upper_s"]-ref["lower_s"])/unit if index else 0.
            if not lower<=shift<=upper:
                raise ValueError("Crossing falls outside its bracket")
            yield dict(**row,initial_rho=rho,initial_tff_s=tff,reference_tff_s=unit,
                       elapsed_tff=row["time_s"]/unit,delta_tff=shift,
                       lower_delta_tff=lower,upper_delta_tff=upper,initial_hash=digest)


if __name__=="__main__":
    out,*roots = map(Path,sys.argv[1:])
    write(out,list(normalize(roots)))
