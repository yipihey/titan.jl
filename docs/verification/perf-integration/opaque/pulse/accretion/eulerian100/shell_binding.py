"""Offline fixed-radius binding quadrature. No correction to saved states."""
import csv
import math
from pathlib import Path
import sys

from cold import terms
from gravity import G, graded_face
from profiles import checkpoint
from spacing import H, flow


def coefficients(a,b):
    """U_shell = -G dm (A m_inner + B dm) for constant density."""
    if not 0 <= a < b:
        raise ValueError("expected increasing nonnegative radii")
    x = a/b
    s = 1+x+x*x
    return (1.5*(1+x)/(b*s), .3*(2+x*(4+x*(6+3*x)))/(b*s*s))


def energy(m,r):
    if len(m)!=len(r):
        raise ValueError("different face counts")
    def shell(l,h,a,b):
        A,B = coefficients(a,b)
        return -G*(h-l)*(A*l+B*(h-l))
    return math.fsum(shell(*args) for args in zip(m,m[1:],r,r[1:]))


def jump(m,r,j,dl,dr):
    # Negative derivative wrt enclosed mass at fixed adjacent masses.
    # Factor out the common mass to reduce cancellation.
    A,B = coefficients(r[j-1],r[j])
    C,D = coefficients(r[j],r[j+1])
    return G*((A-C)*m[j]+(2*B-A)*dl+(C-2*D)*dr)


def face(data,j):
    m,r,u,rho = data
    rc = [(l+h)/2 for l,h in zip(r,r[1:])]
    def mass(k):
        a,b = r[k:k+2]
        return 4*math.pi/3*(b-a)*(a*a+a*b+b*b)*rho[k]
    dl,dr = mass(j-1),mass(j)
    dual = (dl+dr)/2
    flux = 4*math.pi*r[j]**2*u[j]*graded_face(rho,r,rc,u[j],j)
    work = -G*m[j]*dual*u[j]/r[j]**2
    left = m[j-1]/r[j-1] if r[j-1]>0 else 0.
    nodal = G*((left-m[j+1]/r[j+1])/2 + dual/r[j])
    exact = jump(m,r,j,dl,dr)
    gaps = [work+flux*delta for delta in (nodal,exact)]
    if work<=0:
        raise ValueError("expected inward flow")
    return [x/work for x in gaps], [-x/(2*dual) for x in gaps]


def sample(data,band,*,tracer=False):
    _,r,_,_ = data
    faces = {j:face(data,j) for j in range(band.start,band.stop+1)}
    peak = [max(abs(faces[j][0][k]) for j in band) for k in (0,1)]
    totals = [0.,0.]
    for j in band:
        g,kin,visc,_,dt = terms(data,j)
        if tracer:
            dt = (2/3)*(r[j+1]**1.5-r[j]**1.5)/math.sqrt(2)
        for k in (0,1):
            heat = faces[j][1][k]+faces[j+1][1][k]
            if k==0 and not math.isclose(heat,g,rel_tol=1e-8):
                raise ValueError("nodal reconstruction mismatch")
            totals[k] += dt*(heat+kin+visc)
    return *peak,*totals


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("case refinement_or_step peak_nodal peak_shell combined_nodal combined_shell".split())
    for case in ("jump","delayed","ramp","fine","coarse"):
        for n in (1,2,4,8,16):
            writer.writerow([case,n,*sample(*flow(case,n,H),tracer=True)])
    for step in map(int,sys.argv[2:]):
        _,data = checkpoint(Path(sys.argv[1]),step,209,("m","r","u","rho"))
        for name,band in (("transition",range(143,145)),("upstream",range(145,148)),
                          ("cold",range(132,133)),("full",range(132,148))):
            writer.writerow([name,step,*sample(data,band)])
