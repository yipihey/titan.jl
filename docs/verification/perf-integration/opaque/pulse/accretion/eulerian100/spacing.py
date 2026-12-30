"""Inward flow across a change in logarithmic cell width. All indices one-based in CSV."""
import csv
import math
from pathlib import Path
import sys

from cold import terms
from gravity import audit, G, graded_face
from profiles import checkpoint, RSUN


# Run 110 inner logarithmic spacing measured just inside the transition.
H = 0.06459370915909526


def widths(case, n):
    """Log widths in units of the inner step, between R and R exp(20h)."""
    if case == "jump":
        return [1/n]*3, [4/n]*(5*n), [4/n]*3
    if case == "delayed":
        # Same count and interval as ramp. Delay the 4:1 jump by 4h.
        return [1/n]*3, [1/n]*(4*n)+[4/n]*(4*n), [4/n]*3
    if case == "ramp":
        # Midpoint rule integrates a linear ramp exactly, including under refinement.
        return [1/n]*3, [(1+3*(i+.5)/(8*n))/n for i in range(8*n)], [4/n]*3
    if case == "fine":
        return [1/n]*3, [1/n]*(20*n), [1/n]*3
    if case == "coarse":
        return [4/n]*3, [4/n]*(5*n), [4/n]*3
    raise ValueError(case)


def flow(case,n,h,gas=1e-12):
    left,band,right = widths(case,n)
    x = [-sum(left)]
    for w in left+band+right:
        x.append(x[-1]+w)
    r = [math.exp(h*t) for t in x]
    # G M0 = 1, rho(1)=gas*M0. Use the tracer limit for momentum,
    # but include the exact enclosed gas mass in the binding operator.
    return profile(r,gas),range(len(left),len(left)+len(band))


def profile(r, gas):
    u = [-math.sqrt(2/a) for a in r]
    m = [(1+8*math.pi/3*gas*a**1.5)/G for a in r]
    rho = [2*gas/G/(a**1.5+b**1.5) for a,b in zip(r,r[1:])]
    return m,r,u,rho


def point_limit(data,j):
    """Analytic transport-to-force ratio with exact face density, plus reconstruction."""
    _,r,u,rho = data
    l,b,h = r[j-1:j+2]
    ratio = 1.5*(b/l-b/h)/((h/b)**1.5-(l/b)**1.5)
    rc = [(a+c)/2 for a,c in zip(r,r[1:])]
    exact = rho[j]*(1+(h/b)**1.5)/2
    return 1-ratio, ratio*(1-graded_face(rho,r,rc,u[j],j)/exact)


def measure(case,n,h,gas=1e-12,*,limited=False):
    data,band = flow(case,n,h,gas)
    m,r,u,rho = data
    gaps = []
    gravity = kinetic = 0.
    for j in band:
        force,_,gap,_ = audit(*data,[j])
        a,b = point_limit(data,j)
        gaps.append((gap/force, a, b))
        # Uniform mass flux gives the exact transit time for this smooth profile.
        dt = (2/3)*(r[j+1]**1.5-r[j]**1.5)/math.sqrt(2)
        g,k,v,_,_ = terms(data,j,limited=limited)
        if v != 0:
            raise ValueError("unexpected viscosity in analytic infall")
        gravity += dt*g
        kinetic += dt*k
    return [case,n,len(band),*gaps[0],max(abs(x[0]) for x in gaps),gravity,kinetic,gravity+kinetic]


def band_jumps():
    # Same local log widths as the nested z19 pilots. Normalize each tested
    # face to unit radius. The inward upwind density uses two exterior shells.
    for parts in (1,2,4):
        for face,inner,outer in [(117,H,H/parts),(141,H/parts,H),(145,H,4*H)]:
            r = [math.exp(w) for w in (-2*inner,-inner,0,outer,2*outer)]
            data = profile(r,1e-12)
            force,_,gap,_ = audit(*data,[2])
            yield [parts,face,inner,outer,gap/force,*point_limit(data,2)]


def observed(root,step):
    _,data = checkpoint(root,step,209,("m","r","u","rho","T"))
    m,r,u,rho,T = data
    for j in range(141,147):
        force,_,gap,_ = audit(*data[:4],[j])
        g,k,v,_,dt = terms(data[:4],j)
        yield [step,j+1,r[j]/RSUN,math.log(r[j]/r[j-1]),math.log(r[j+1]/r[j]),
               -u[j]/math.sqrt(2*G*m[j]/r[j]),gap/force,T[j],g,k,v,dt]


if __name__=="__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    if len(sys.argv)==1:
        writer.writerow("grid factor shells first_gap geometry reconstruction peak_abs_gap gravity kinetic sum".split())
        for case in ("jump","delayed","ramp","fine","coarse"):
            for n in (1,2,4,8,16):
                writer.writerow(measure(case,n,H))
    elif sys.argv[1:] == ["--bands"]:
        writer.writerow("parts parent_face log_left log_right gap geometry reconstruction".split())
        writer.writerows(band_jumps())
    else:
        writer.writerow("step face r_Rsun log_left log_right speed_over_ff gap T_K gravity kinetic viscosity transit_s".split())
        for step in map(int,sys.argv[2:]):
            writer.writerows(observed(Path(sys.argv[1]),step))
