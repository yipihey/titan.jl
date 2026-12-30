"""Re-evaluate mechanical work on the actual graded pilot radii, without evolving."""
from bisect import bisect_left
import csv
import math
from pathlib import Path
import sys

from cold import terms
from gravity import audit, graded_face
from profiles import checkpoint


def project(data, target, model):
    """Preserve mass at common faces. Interpolate log inward speed in log r."""
    m, r, u, rho = data
    if not target or target[0]!=r[0] or target[-1]!=r[-1] or any(a >= b for a,b in zip(target,target[1:])):
        raise ValueError("bad target mesh")
    mass, speed, density = [0.]*len(target), [0.]*len(target), [0.]*(len(target)-1)
    for i, x in enumerate(target):
        j = bisect_left(r,x)
        if x == r[j]:
            mass[i],speed[i] = m[j],u[j]
            continue
        j -= 1
        if not 1 < j < len(rho)-1 or max(u[j:j+2]) >= 0:
            raise ValueError("requires interior inward flow")
        if model == "infall":
            p = 1.5
        elif model == "local":
            # Estimate the local slope from adjacent means placed at log midpoints.
            p = 2*math.log(rho[j-1]/rho[j+1])/math.log((r[j+1]*r[j+2])/(r[j-1]*r[j]))
        else:
            raise ValueError(model)
        t = math.log(x/r[j])/math.log(r[j+1]/r[j])
        speed[i] = u[j]*math.exp(t*math.log(u[j+1]/u[j]))
        a = (3-p)*math.log(r[j+1]/r[j])
        fraction = t if a == 0 else math.expm1(a*t)/math.expm1(a)
        mass[i] = m[j]+fraction*(m[j+1]-m[j])
    for j,(l,h) in enumerate(zip(target,target[1:])):
        i = bisect_left(r,l)
        if (l,h) == (r[i],r[i+1]):
            density[j] = rho[i]
        else:
            density[j] = (mass[j+1]-mass[j])/(4*math.pi/3*(h**3-l**3))
            if density[j] <= 0:
                raise ValueError("nonpositive projected density")
    return mass,target,speed,density


def work(data, lo, hi):
    m,r,u,rho = data
    rc = [(a+b)/2 for a,b in zip(r,r[1:])]
    if max(u[lo:hi+1]) >= 0:
        raise ValueError("outflow")
    incoming = -4*math.pi*r[hi]**2*u[hi]*graded_face(rho,r,rc,u[hi],hi)
    gravity = kinetic = visc = peak = 0.
    for j in range(lo,hi):
        force,_,gap,_ = audit(*data,[j])
        peak = max(peak,abs(gap/force))
        g,k,v,_,_ = terms(data,j)
        weight = (m[j+1]-m[j])/incoming
        gravity += g*weight
        kinetic += k*weight
        visc += v*weight
    return [incoming,peak,gravity,kinetic,visc,gravity+kinetic+visc]


def ramp(r, n, transition=144):
    """ABN02 grade_log for four-way refinement, default transition at face 145."""
    target = r.copy()
    left = transition-n
    span = math.log(r[left+2*n]/r[left])
    for q in range(1,2*n):
        fraction = (q+3*q*q/(4*n))/(5*n)
        target[left+q] = r[left]*math.exp(span*fraction)
    return target


def compare(data, pilot):
    _,r,_,_ = data
    if len(pilot) != len(r) or any(not math.isclose(x,y,rel_tol=1e-14)
                                  for x,y in zip(ramp(r,4),pilot)):
        raise ValueError("pilot grid mismatch")
    # Include flanking shells touched by the widest reconstruction stencil.
    yield [0,"native",*work(data,133,155)]
    for n in (1,2,4,6,8):
        target = pilot if n == 4 else ramp(r,n)
        for model in ("infall","local"):
            yield [n,model,*work(project(data,target,model),133,155)]


if __name__ == "__main__":
    archive,pilot = map(Path,sys.argv[1:3])
    _,(target,) = checkpoint(pilot,0,209,("r",))
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step grade_log model incoming_g_s peak_abs_deficit gravity kinetic visc sum".split())
    for step in map(int,sys.argv[3:]):
        _,data = checkpoint(archive,step,209,("m","r","u","rho"))
        for n,model,*values in compare(data,target):
            writer.writerow([step,n,model,*(f"{v:.10g}" for v in values)])
