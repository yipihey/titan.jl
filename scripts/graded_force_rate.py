"""Fixed-face velocity rates at the density brackets in graded_core_convergence."""
import csv
from fractions import Fraction
import math
import struct
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_forces import snapshot
from compare_line_profiles import write_table
from force_window import TERMS


def flux(r,u,q,j):
    """Outward g/s, graded van Leer interpolation at zero-based internal face j."""
    if j == 0:
        return 0.
    return 4*math.pi*r[j]**2*u[j]*face_value(r,u,q,j)


def face_value(r,u,q,j,*,centres=None):
    """Graded van Leer reconstruction at an interior face."""
    if not 0<j<len(q):
        raise ValueError("Expected interior face")
    direction = 1 if u[j]>=0 else -1
    k = j-1 if direction==1 else j
    value = q[k]
    if 0 < k < len(q)-1:
        d,b = k+direction,k-direction
        def center(i):
            return (r[i]+r[i+1])/2 if centres is None else centres[i]
        up = (q[k]-q[b])/(center(k)-center(b))
        down = (q[d]-q[k])/(center(d)-center(k))
        if (up>0 and down>0) or (up<0 and down<0):
            # Equivalent to graded_face for the moderate density slopes here.
            x,y = (r[j]-center(k))*up,(center(d)-r[j])*down
            value += (q[d]-q[k])*(x/(x+y))
    return value


def response(a,r,b):
    """Numerical / analytic pressure force for uniform density and P=P0-Cr²."""
    def mean_square(x,y):
        return 0.6*(y**5-x**5)/(y**3-x**3)
    return 3*r*(mean_square(r,b)-mean_square(a,r))/(b**3-a**3)


def inflow(r,u,rho,j):
    """Reconstruct mass and momentum rates for the two adjacent inflowing shells."""
    def zone(i):
        lo,hi = (flux(r,u,rho,k) for k in (i,i+1))
        if lo>0 or hi>=0:
            raise ValueError("Expected central inflow")
        flow = (lo+hi)/2
        du,dv = u[i+1]-u[i],u[i+2]-u[i+1]
        # Runs 106–108 use the original harmonic slope at negative flux.
        a,b = du/(r[i+1]-r[i]),dv/(r[i+2]-r[i+1])
        slope = 2*a*b/(a+b) if a*b>0 else 0.
        return flow,flow*(u[i+1]-slope*(r[i+1]-r[i])/2)
    left,right = zone(j-1),zone(j)
    return left[0]-right[0],left[1]-right[1]


def transport_response(r,j):
    """Uniform density and u=-r in dimensionless units."""
    grid = [v/r[j] for v in r[:j+3]]
    mdot,pdot = inflow(grid,[-v for v in grid],[1.]*(len(grid)-1),j)
    mass = 2*math.pi*(grid[j+1]**3-grid[j-1]**3)/3
    return -(pdot+mdot)/mass


def rates(s,j):
    r,u,rho = (s.state[k] for k in ("r","u","rho"))
    mass = (s.mass[j-1]+s.mass[j])/2
    mdot,pdot = inflow(r,u,rho,j)
    forces = {key:s.frame["mom_"+key][j-1] for key in TERMS}
    if struct.unpack("f",struct.pack("f",pdot/mass))[0]!=forces["advection"]:
        raise ValueError("Reconstructed momentum transport differs from solver")
    correction = -u[j]*mdot/mass
    result = dict(mass=mass,mdot=mdot,u=u[j],**forces,correction=correction,
                  velocity_rate=forces["net"]+correction)
    if not all(map(math.isfinite,result.values())):
        raise ValueError("Nonfinite force budget")
    return result


def measure(root,row):
    def load(side):
        k = int(row[side])
        path = root/"ck"/f"ck_{k:09d}.h5"
        s = snapshot(root,k)
        if file_digest(path)!=row[side+"_sha"] or len(s.mass)!=int(row["nz"]):
            raise ValueError("Different checkpoint")
        return s
    a,b = load("left"),load("right")
    r = a.state["r"]
    j = r.index(float(row["r_cm"]))
    dt = float(Fraction(b.time)-Fraction(a.time)+Fraction(b.time_lo)-Fraction(a.time_lo))
    if dt<=0 or r!=b.state["r"] or int(row["right"])!=int(row["left"])+1:
        raise ValueError("Need consecutive fixed-grid states")
    x,y = rates(a,j),rates(b,j)
    mean = {k:(x[k]+y[k])/2 for k in x}
    weight = float(row["weight"])
    matched = {k:x[k]+weight*(y[k]-x[k]) for k in x}
    if any(matched[k]!=float(row["u_cm_s" if k=="u" else k]) for k in (*TERMS,"u")):
        raise ValueError("Different interpolated force or velocity")
    model = response(*r[j-1:j+2])
    return dict(log_nH=row["log_nH"],nz=row["nz"],face=j,r_cm=r[j],dt=dt,
                response=model,scaled_support=matched["pressure"]/(-matched["gravity"]*model),
                transport_response=transport_response(r,j),matched_rate=matched["velocity_rate"],
                matched_transport=matched["advection"]+matched["correction"],
                homologous=-matched["u"]**2/r[j],du_dt=(y["u"]-x["u"])/dt,
                dm_dt=(y["mass"]-x["mass"])/dt,**mean)


if __name__=="__main__":
    roots = dict(zip(("101","137","209"),map(Path,sys.argv[1:4]),strict=True))
    with Path(sys.argv[4]).open() as stream:
        rows = [measure(roots[r["nz"]],r) for r in csv.DictReader(stream)]
    write_table(sys.stdout,rows)
