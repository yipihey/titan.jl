"""Stationary spherical transfer reference using physical impact parameters.

Extinction and the signed source per cm are constant within each shell.
The incident isotropic intensity cancels in the net flux. No fitted
Eddington factors, ray history or moment equations enter the reference.
"""
from math import cos, exp, expm1, fsum, pi, sqrt, ulp
from pathlib import Path
import sys

from check_hot_background import C
from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import save


def quadrature(n):
    """Gauss-Legendre nodes on [0,1], obtained from the three-term recurrence."""
    for i in range(1,n+1):
        x = cos(pi*(i-.25)/(n+.5))
        for _ in range(20):
            a,b = 1.,x
            for k in range(2,n+1):
                a,b = b, ((2*k-1)*x*b-(k-1)*a)/k
            derivative = n*(a-x*b)/(1-x*x)
            if abs(b/derivative)<=2*ulp(1.):
                break
            x -= b/derivative
        else:
            raise ValueError("Legendre root did not converge")
        yield (1+x)/2, 1/((1-x*x)*derivative**2)


def flux(r,chi,q,n):
    """Return net F/c at each sphere from a continuous-angle intensity integral."""
    count = len(q)
    check(len(r)==count+1 and len(chi)==count and r[0]==0 and min(chi)>0,
          "Expected a positive extinction at every radius")
    source = [a/b for a,b in zip(q,chi,strict=True)]
    terms = [[] for _ in q]
    points = list(quadrature(n))
    for turn in range(count):
        # The half chord in the turning annulus is proportional to t.
        # This change of variable regularizes the square root at tangency.
        radius = r[turn+1]
        area = (radius-r[turn])*(radius+r[turn])
        for t,w in points:
            z = sqrt(area)*t
            path = []
            for k in range(turn,count):
                if k==turn:
                    distance = z
                else:
                    next_z = sqrt((r[k+1]-radius)*(r[k+1]+radius)+area*t*t)
                    distance = (r[k+1]-r[k])*(r[k+1]+r[k])/(next_z+z)
                    z = next_z
                path.append(-expm1(-distance*chi[k]))
            inward = [0.]*len(path)
            intensity = 0.
            for h in reversed(range(len(path))):
                inward[h] = intensity
                intensity += (source[turn+h]-intensity)*path[h]
            for h,loss in enumerate(path):
                k = turn+h
                intensity += (source[k]-intensity)*loss
                terms[k].append((w*t/2)*(area/r[k+1]**2)*(intensity-inward[h]))
    return [fsum(a) for a in terms]


def analytic():
    """Independent outer flux of a uniformly emitting, absorbing sphere."""
    for depth in (.2,1.,10.,100.):
        x = 2*depth
        for contrast in (1.,0.,-.25):
            expected = contrast*(1-2*(1-(1+x)*exp(-x))/x**2)/4
            for r in ([0.,1.],[0.,.17,.41,.97,1.]):
                chi = [depth]*(len(r)-1)
                actual = flux(r,chi,[contrast*v for v in chi],64)[-1]
                # Absolute allowance for the longest sum, in units of
                # the incident intensity. The dark contrast is exact.
                check(abs(actual-expected)<=len(r)*64*ulp(1.) and
                      (contrast!=0. or actual==0.),"Uniform sphere integral")
                yield dict(depth=depth,contrast=contrast,shells=len(chi),
                           expected=expected,actual=actual,gap=actual-expected)


def boundary_response(medium):
    """Separate transmitted illumination from fixed emissivity, including frozen scattering.

    With no material emission the signed source is -chi*B. With no
    illumination it is q+chi*B. Only the sum represents this medium.
    """
    r = [0.]+[x["r"] for x in medium]
    chi = [x["chi"] for x in medium]
    q = [x["q"] for x in medium]
    incident = [-x["chi"]*x["bath"] for x in medium]
    fixed = [a-b for a,b in zip(q,incident,strict=True)]
    for order in (64,128):
        light = flux(r,chi,incident,order)
        dark = flux(r,chi,fixed,order)
        for j,(a,b) in enumerate(zip(light,dark,strict=True),2):
            yield dict(order=order,face=j,incident_only=C*a,fixed_sources=C*b)


def reference(medium):
    r = [0.]+[x["r"] for x in medium]
    for order in (8,16,32,64,128):
        result = flux(r,[x["chi"] for x in medium],[x["q"] for x in medium],order)
        for k,value in enumerate(result,2):
            yield dict(order=order,face=k,r_cm=r[k-1],flux=C*value)


if __name__=="__main__":
    source,out = map(Path,sys.argv[1:])
    save(out/"uniform.csv",analytic())
    save(out/"reference.csv",reference(list(rows(source))))
