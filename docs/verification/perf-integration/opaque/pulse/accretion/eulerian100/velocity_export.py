"""Check the new fixed-face fields against original cloud checkpoints and frames."""
import csv
import math
from pathlib import Path
import struct
import sys
import tomllib

from force_window import saved_frames
from graded_force_rate import flux
from profiles import checkpoint


def correction(r,u,rho,outer_density):
    """Mass change of each dual cell from the two nonshared bounding fluxes."""
    n = len(rho)
    if not (len(r)==len(u)==n+1 and r[0]==u[0]==0):
        raise ValueError("expected regular spherical origin")
    mass = [4*math.pi/3*d*(b-a)*(a*a+a*b+b*b) for a,b,d in zip(r,r[1:],rho)]
    flow = [flux(r,u,rho,j) for j in range(n)]
    donor = outer_density if u[n]<0 else rho[-1]
    flow.append(4*math.pi*r[n]**2*u[n]*donor)
    return [-u[j]*(flow[j-1]-flow[j+1])/(mass[j-1]+mass[j]) for j in range(1,n)]


def verify(run,export,step):
    bc = tomllib.loads((run/"boundary.toml").read_text())
    if bc["outer_kind"]!="inflow":
        raise ValueError("need the prescribed cloud inflow")
    _,t,old = next(saved_frames(run,step,step))
    _,time,new = next(saved_frames(export,step,step))
    n = len(old["mom_net"])
    if time!=t or list(new)!=[*old,"mom_mass_term","mom_du_dt"]:
        raise ValueError("different time or schema")
    block = struct.Struct(f"<{n}f")
    for k in old:
        if block.pack(*old[k])!=block.pack(*new[k]):
            raise ValueError(f"changed original field {k} at step {step}")
    _,arrays = checkpoint(run,step,n,("r","u","rho"))
    expected = correction(*arrays,bc["rho_outer"])
    for j,c in enumerate(expected):
        net = old["mom_net"][j]
        term = new["mom_mass_term"][j]
        rate = new["mom_du_dt"][j]
        # Independent reconstruction changes the order of double-precision
        # products. Check conversion to Float32 before checking cancellation.
        if struct.pack("f",c)!=struct.pack("f",term) or net!=new["mom_net"][j]:
            raise ValueError(f"momentum mismatch at {step} zone {j+1}")
        scale = abs(net)+abs(term)+abs(rate)
        if not (math.isfinite(scale) and abs(math.fsum((net,term,-rate)))<=scale/(2**24-1)):
            raise ValueError(f"unclosed velocity rate at {step} zone {j+1}")
        yield step,j+1,net,term,rate
    if not all(math.isnan(new[k][-1]) for k in ("mom_mass_term","mom_du_dt","mom_net")):
        raise ValueError("surface needs a separate equation")


if __name__=="__main__":
    source,replay = map(Path,sys.argv[1:])
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["step","zone","mom_net","mom_mass_term","mom_du_dt"])
    for step in (189,205):
        writer.writerows(verify(source,replay,step))
