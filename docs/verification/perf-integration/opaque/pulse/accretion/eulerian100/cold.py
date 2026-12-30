"""Snapshot mechanical terms in the screened 209-zone cold precursor."""
import csv
import math
import sys
from pathlib import Path

from force_window import saved_frames
from gravity import G, graded_face
from profiles import checkpoint


def energy_fraction(a,b,capacity,divergence):
    # Match _momentum_fraction and the cap in _resid_uz_avchi_range!.
    q = min(abs(a/b),abs(b/a)) if a*b>0 else 0.
    raw = 2*(q/(1+q*q))**2
    positive = (divergence+math.hypot(divergence,1e-100))/2
    psi = .5-(positive-.5e-100)/(capacity+1e-100)
    cap = (psi+math.hypot(psi,1e-8))/2
    return (raw+cap-math.hypot(raw-cap,1e-8))/2


def terms(data, k, *, limited=False):
    m,r,u,rho = data
    rc = [(l+h)/2 for l,h in zip(r,r[1:])]
    dm = [4*math.pi/3*d*(h**3-l**3) for l,h,d in zip(r,r[1:],rho)]
    def face(j):
        flux = 4*math.pi*r[j]**2*u[j]*graded_face(rho,r,rc,u[j],j)
        mass = (dm[j-1]+dm[j])/2
        jump = G*((m[j-1]/r[j-1]-m[j+1]/r[j+1])/2 + mass/r[j])
        gap = flux*jump - mass*u[j]*G*m[j]/r[j]**2
        up = j-1 if flux >= 0 else j
        return flux, gap/(2*mass), flux*(u[up+1]-u[up])**2/8
    lo, gl, sl = face(k)
    hi, gh, sh = face(k+1)
    f = (lo+hi)/2
    j = k if f >= 0 else k+1
    a = (u[j]-u[j-1])/(r[j]-r[j-1])
    b = (u[j+1]-u[j])/(r[j+1]-r[j])
    slope = 2*a*b/(a+b) if a*b>0 else 0.
    uz = u[j]+slope*(rc[k]-r[j])
    du = u[k+1]-u[k]
    if limited:
        capacity = abs(f)*du**2
        kin = (capacity*(.5-energy_fraction(a,b,capacity,sh-sl))+sl-sh)/dm[k]
    else:
        kin = (f*du*((u[k]+u[k+1])/2-uz)+sl-sh)/dm[k]
    div = 4*math.pi*(r[k+1]**2*u[k+1]-r[k]**2*u[k])*rho[k]/dm[k]
    shear = du/(r[k+1]-r[k])-(u[k+1]/r[k+1]+u[k]/r[k])/2
    stress = (4/3)*rho[k]*(2*(r[k+1]-r[k]))**2*div*shear if div<0 and shear<0 else 0.
    visc = -stress*4*math.pi*rc[k]**3*(u[k+1]/r[k+1]-u[k]/r[k])/dm[k]
    return -(gl+gh),kin,visc,div,dm[k]/abs(f)


def sample(root, start, stop):
    for step, _, frame in saved_frames(root,start,stop):
        _, data = checkpoint(root,step,209,("m","r","u","rho","T"))
        for k in range(129,136):
            temp = data[4][k]
            assert math.isclose(math.log10(temp),frame["logT"][k],abs_tol=1e-6)
            gravity,kin,visc,div,cross = terms(data[:4],k)
            yield [step,k+1,temp,data[3][k],gravity,kin,visc,div,cross,
                   -frame["h2_line_net"][k]/data[3][k],frame["cv_heat"][k],frame["cv_mach"][k]]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("step zone T_K rho grav_heat kinetic_heat viscosity_heat div_s_inv flow_s h2_heat conv_heat Mach".split())
    for row in sample(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])):
        writer.writerow([f"{x:.9g}" for x in row])
