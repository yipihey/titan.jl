"""Compare fixed-grid inflow near the first protostellar deceleration."""
from bisect import bisect_left
import csv
import math
from pathlib import Path
import sys

from collapse import MH
from compare import rows
from contraction import enclosed
from gravity import graded_face
from profiles import checkpoint, RSUN, MSUN

RADII = (.01, .05, .1, .3, .5, 1., 2., 5., 10.)


def profile(arrays, radii=RADII):
    m,r,u,d = arrays
    if (not len(m)==len(r)==len(u)==len(d)+1 or m[0]!=0 or r[0]!=0 or u[0]!=0
            or not all(math.isfinite(x) for a in arrays for x in a)):
        raise ValueError("invalid origin or state")
    for k,rho in enumerate(d):
        a,b = r[k:k+2]
        mass = (4*math.pi/3)*(b-a)*(a*a+a*b+b*b)*rho
        if b<=a or rho<=0 or not math.isclose(mass,m[k+1]-m[k],rel_tol=1e-6):
            raise ValueError("invalid shell mass")
    rc = [(a+b)/2 for a,b in zip(r,r[1:])]
    def face(i):
        flux = -4*math.pi*r[i]**2*u[i]*graded_face(d,r,rc,u[i],i)
        return r[i]/RSUN,-3*u[i]/r[i],flux/MSUN,flux/m[i]
    for radius in radii:
        x = radius*RSUN
        j = bisect_left(r,x)
        if j<2 or j>=len(d):
            raise ValueError("aperture needs two nonzero interior faces")
        yield radius,enclosed(m,r,x)/MSUN,*face(j-1),*face(j)


def read(root,step,n):
    _,arrays = checkpoint(root,step,n,("m","r","u","rho"))
    if len(arrays[-1])!=n:
        raise ValueError("wrong mesh")
    m,r,u,d = arrays
    return d[0],r[1]/RSUN,m[1]/MSUN,-3*u[1]/r[1],list(profile(arrays))


def compare(fresh,archive,parent):
    density = [MH*10**float(r["logn_c"]) for r in rows(parent/"diagnostics.csv")]
    for label,root,step in (("archive",archive,225),("fresh",fresh,175)):
        target = read(root,step,100)
        k = next(i for i,rho in enumerate(density) if rho>=target[0])
        if k==0:
            raise ValueError("unbracketed state")
        for name,index,state in ((label,step,target),("left",k-1,read(parent,k-1,209)),
                                 ("right",k,read(parent,k,209))):
            if name!=label and not math.isclose(state[0],density[index],rel_tol=1e-10):
                raise ValueError("density clock and checkpoint disagree")
            for row in state[-1]:
                yield label,name,index,*state[:-1],*row


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("target run step rho_c r1_Rsun m1_Msun compression_s_inv radius_Rsun mass_Msun inner_Rsun inner_rate_s_inv inner_inflow_Msun_s inner_growth_s_inv outer_Rsun outer_rate_s_inv outer_inflow_Msun_s outer_growth_s_inv".split())
    for row in compare(*map(Path,sys.argv[1:])):
        writer.writerow([x if isinstance(x,str) else f"{x:.10g}" for x in row])
