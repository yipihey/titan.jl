"""Endpoint force work versus binding release on the fixed accretion mesh."""
from itertools import pairwise
from math import expm1, fsum, log, pi, ulp
from pathlib import Path
import sys
import tomllib

from check_ir_mass import face_density
from check_radiation_trace import rows, save
from cloud_centre import L_SUN
from cloud_spectrum import check, checkpoint
from compare_cloud_forces import R_SUN
from compare_cloud_states import read, shell_volume
from force_window import G


def integrals(a,b,enclosed,rho,halo):
    """Integrate g and r³g across a constant-density layer in a uniform halo core."""
    coefficient = 4*pi/3
    A = enclosed - coefficient*rho*a**3
    B = coefficient*(rho+halo)
    check(a>0 or A==0,"Point mass at origin")
    first = (A*(1/a-1/b) if a else 0.) + B*(b*b-a*a)/2
    third = A*(b*b-a*a)/2 + B*(b**5-a**5)/5
    return G*first,G*third


def shell_jump(lo,r,hi,mass,inner,outer,halo):
    """Difference of adjacent volume-mean potentials. Exterior constants cancel."""
    p,q = integrals(lo,r,mass,inner,halo)
    mass += inner*shell_volume(lo,r)
    v,w = integrals(r,hi,mass,outer,halo)
    return (q-lo**3*p)/(r**3-lo**3) + (hi**3*v-w)/(hi**3-r**3)


def split_mass(bounds,mass,exponent):
    """Split a shell with rho proportional to r^(-exponent), preserving its mass."""
    n = len(bounds)-1
    scale = (3-exponent)*log(bounds[-1]/bounds[0])
    fractions = [expm1(scale*i/n)/expm1(scale) if scale else i/n for i in range(n+1)]
    return [mass*(y-x) for x,y in pairwise(fractions)]


def refine_face(state,j,halo,original):
    """Two possible within-cell profiles with identical coarse masses and nodal speed."""
    r,m,d,u = (state[k] for k in ("r","m","rho","u"))
    lo,x,hi = r[j-1:j+2]
    check(0<lo<x<hi<=halo["r_tab"][0] and u[j]<0,"Expected infall inside halo core")
    q = hi/x
    # This profile construction assumes equal logarithmic intervals. Bound
    # roundoff in exponentiating the original grid and dividing adjacent radii.
    check(abs(x/lo-q)<=64*ulp(q),"Unequal log widths")
    slope = -log(d[j]/d[j-1])/log(q)
    h = halo["rho_tab"][0]
    g = G*(m[j]+4*pi/3*h*x**3)/(x*x)
    for kind,p in (("smooth",slope),("jump",0.)):
        for n in (1,2,4,8,16,32,64):
            density = []
            grid = [lo]
            for a,b,rho in ((lo,x,d[j-1]),(x,hi,d[j])):
                bounds = [a*(b/a)**(i/n) for i in range(n)]+[b]
                mass = rho*shell_volume(a,b)
                parts = split_mass(bounds,mass,p)
                check(all(y>0 for y in parts) and abs(fsum(parts)-mass)<=2*ulp(mass),
                      "Subshell mass mismatch")
                density.extend(y/shell_volume(t,v) for y,(t,v) in zip(parts,pairwise(bounds),strict=True))
                grid.extend(bounds[1:])
            # Original outer neighbour supplies the limiter at n=1.
            grid.append(r[j+2])
            density.append(d[j+1])
            centres = [(a+b)/2 for a,b in pairwise(grid)]
            donor = face_density(density,centres,grid,u[j],n)
            a,b = grid[n-1],grid[n+1]
            left = density[n-1]*shell_volume(a,x)
            right = density[n]*shell_volume(x,b)
            M = (left+right)/2
            jump = G*((m[j]-left)/a-(m[j]+right)/b)/2+G*M/x+pi*G*h*(b*b-a*a)/3
            factor = 4*pi*x*x*donor*jump/(M*g)
            if n==1:
                check(abs(factor-original)<=64*ulp(original),"Coarse ratio mismatch")
            yield dict(face=j+1,profile=kind,exponent=p,split=n,
                       binding_over_force=factor,heat_over_force=factor-1,
                       limit=1. if kind=="smooth" else 2*d[j]/(d[j-1]+d[j]))


def audit(name,step,s,halo,table):
    r,m,d,u = (s[k] for k in ("r","m","rho","u"))
    check(r[0]==m[0]==u[0]==0,"Expected regular origin")
    centres = [(a+b)/2 for a,b in pairwise(r)]
    dm = [x*shell_volume(a,b) for x,(a,b) in zip(d,pairwise(r),strict=True)]
    radius = halo["r_tab"][0]
    h = halo["rho_tab"][0]
    residual = 0.
    for j,row in zip(range(1,len(d)),table,strict=True):
        q = {k:float(v) for k,v in row.items()}
        lo,x,hi = r[j-1:j+2]
        left,right = dm[j-1:j+1]
        check((q["step"],q["face"],q["r_cm"],q["u"],q["left_dm"],q["right_dm"])==
              (step,j+1,x,u[j],left,right),"Wrong geometry, step or shell mass")
        M = (left+right)/2
        donor = face_density(d,centres,r,u[j],j)
        area = 4*pi*x*x
        check(q["mdot"]==area*u[j]*donor,"Different donor or flux")
        binding = -q["mdot"]*q["jump"]
        force = -M*u[j]*q["g"]
        heat = binding-force
        inner = heat*(left/(left+right))
        check(q["heat"]==heat and q["shell_heat"]==residual+inner,"Wrong energy split")
        residual = heat-inner
        if hi>radius:
            continue
        # Compute the jump without subtracting the large constant halo
        # offset. Account for rounding in the native absolute potentials.
        g = G*(m[j]+(4*pi/3)*h*x**3)/(x*x)
        jump = G*((m[j-1]/lo if lo else 0.)-m[j+1]/hi)/2 + G*M/x + pi*G*h*(hi**2-lo**2)/3
        scale = max(abs(halo["phi_tab"][0]),G*m[j+1]/hi,G*M/x,abs(jump))
        check(abs(g-q["g"])<=4*ulp(g) and abs(jump-q["jump"])<=8*ulp(scale),
              "Wrong halo or potential gradient")
        width = (hi-lo)/2
        exact = shell_jump(lo,x,hi,m[j-1],d[j-1],d[j],h)
        yield dict(path=name,step=step,face=j+1,r_sun=x/R_SUN,
                   contrast=d[j]/d[j-1],density_factor=area*donor*width/M,
                   potential_factor=q["jump"]/(q["g"]*width),
                   mean_over_node=exact/q["jump"],force=force/L_SUN,
                   binding=binding/L_SUN,heat=heat/L_SUN,shell=q["shell_heat"]/L_SUN,
                   mean_heat=(-q["mdot"]*exact-force)/L_SUN)


def report(root,native,out):
    anchor = root/"anchor"
    halo = tomllib.loads((anchor/"boundary.toml").read_text())["ext_halo"]
    profiles,summary,refined = [],[],[]
    clocks = []
    for name,steps in (("managed",range(1628,1633)),("branch",range(1629,1631))):
        data = rows(native/(name+".csv"))
        offset = 0
        for step in steps:
            path = checkpoint(anchor,step) if name=="managed" else root/name/f"trial-{step}.h5"
            _,clock,state = read(path,precise=True)
            stop = offset+len(state["rho"])-1
            block = data[offset:stop]
            profile = list(audit(name,step,state,halo,block))
            profiles.extend(profile)
            if name=="managed" and step==steps[-1]:
                for row in profile:
                    if 21<=row["face"]<=24:
                        refined.extend(refine_face(state,row["face"]-1,halo,row["binding"]/row["force"]))
            peak = max(block,key=lambda r:abs(float(r["heat"])))
            total = fsum(float(r["heat"]) for r in block)/L_SUN
            summary.append(dict(path=name,step=step,peak_face=peak["face"],
                                peak_heat=float(peak["heat"])/L_SUN,net=total,
                                absolute=fsum(abs(float(r["heat"])) for r in block)/L_SUN))
            offset = stop
        check(offset==len(data),"Unexpected trailing data")
        clocks.append(clock)
    check(clocks[0]==clocks[1],"Different final clock")
    out.mkdir()
    save(out/"faces.csv",profiles)
    save(out/"summary.csv",summary)
    save(out/"refinement.csv",refined)


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
