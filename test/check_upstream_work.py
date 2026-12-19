"""Mechanical and H₂ powers from paired checkpoint and Explorer data upstream of a shock."""
from math import frexp, isfinite, ldexp, log10, pi
from pathlib import Path
import sys
import tomllib

from check_cloud_energy import f32
from check_formation_density import SCHEMES
from check_formation_work import gravity_work, kinetic_flux
from check_ir_mass import face_density
from cloud_acoustics import dual_mass
from cloud_centre import M_SUN, L_SUN
from cloud_chemistry import D0_H2, M_H, rate
from cloud_prefix import pinned_provenance
from cloud_viscosity import tensor_stress
from compare_cloud_states import checkpoint_frames, shell_volume
from compare_projection_window import save


def half_width(x):
    """Larger Float32 half spacing, including powers of two and subnormals."""
    if not isfinite(x):
        raise ValueError("Missing Float32 sample")
    return ldexp(1.,max(frexp(x)[1]-25,-150)) if x else 2.**-150


def pressure(s,frame,anchor,shell):
    """Recover gas pressure and estimate rounding from two Explorer fields.

    Shell and anchor are one-based. Start at a nonzero measured Pt/P.
    Follow pressure differences outwards. Use the checkpoint w at both faces.
    """
    if not 1<=anchor<=shell<=len(s["rho"]):
        raise ValueError("Pressure requires an interior anchor")
    def turbulent(i):
        a,b=s["w"][i:i+2]
        return s["rho"][i]*(a*a+b*b)/3
    ratio=frame["cv_PtP"][anchor-1]
    err=half_width(ratio)
    start=turbulent(anchor-1)
    if ratio<=err or start<=0:
        raise ValueError("Need resolved turbulent pressure")
    total=start+start/ratio
    width=(start/ratio)*err/(ratio-err)
    for j in range(anchor,shell):
        acceleration=frame["mom_pressure"][j-1]
        scale=dual_mass(s,j)/(4*pi*s["r"][j]**2)
        total-=acceleration*scale
        width+=half_width(acceleration)*scale
    gas=total-turbulent(shell-1)
    if not width<gas:
        raise ValueError("Unresolved gas pressure")
    return gas,width


def carried_speed(s,k):
    """Van Leer reconstruction from three face speeds for inward transport."""
    r,u=s["r"],s["u"]
    a,b=u[k-1:k+1]
    left=(b-a)/(r[k]-r[k-1])
    right=(u[k+1]-b)/(r[k+1]-r[k])
    slope=2*left*right/(left+right) if left*right>0 else 0.
    return b-slope*(r[k]-r[k-1])/2


def kinetic(s,k,lo,hi):
    """Instantaneous kinetic advection contribution to gas heating."""
    u=s["u"]
    if not (0<k<len(u)-1 and lo<0 and hi<0):
        raise ValueError("Expected two inward fluxes")
    a,b=u[k-1:k+1]
    speed=carried_speed(s,k)
    adv=(lo+hi)/2*(b-a)*((a+b)/2-speed)
    return adv+kinetic_flux(u,k-1,lo)-kinetic_flux(u,k,hi)


def check_faces(s,frame,faces,k):
    """Check the mass and momentum reconstructions against both bounding faces."""
    for j in (k-1,k):
        left,face,right=faces[j-2:j+1]
        if max(left.rate,face.rate,right.rate)>=0:
            raise ValueError("Inflow required across the momentum stencil")
        incoming=(left.rate+face.rate)*carried_speed(s,j)/2
        outgoing=(face.rate+right.rate)*carried_speed(s,j+1)/2
        if (f32((incoming-outgoing)/face.dual)!=frame["mom_advection"][j-1]
                or f32(-face.gravity)!=frame["mom_gravity"][j-1]):
            raise ValueError("Inconsistent force reconstruction")


def fraction_transport(x,inner,outer,left_rate,right_rate):
    """Mass times the change in a mass-specific fraction due to advection."""
    return left_rate*(inner-x)-right_rate*(outer-x)


def drift(row):
    """Instantaneous xH₂ derivative. The binding energy conversion cancels."""
    return (row["h2_binding"]+row["face_density_h2_adv"])*L_SUN/row["h2_scale_erg"]


def sample(step,s,frame,h,halo,anchor,k):
    i=k-1
    r,u,rho=s["r"],s["u"],s["rho"]
    if not (1<anchor<k and k+3<=len(rho) and r[0]==u[0]==0):
        raise ValueError("Missing interior stencil")
    for j in range(anchor-2,k+2):
        for name,x in (("logT",log10(s["T"][j])),("logrho",log10(rho[j])),
                       ("xH2",s["x_chem_2"][j]),("u",(u[j]+u[j+1])/2e5)):
            if f32(x)!=frame[name][j]:
                raise ValueError("Different checkpoint and profile in "+name)
    p,width=pressure(s,frame,anchor,k)
    other,span=pressure(s,frame,anchor-1,k)
    if abs(p-other)>width+span:
        raise ValueError("Inconsistent pressure anchors")
    v=shell_volume(r[i],r[k])
    compression=4*pi*p*(r[i]**2*u[i]-r[k]**2*u[k])
    _,visc=tensor_stress(h,r[i],r[k],u[i],u[k],rho[i],0.)
    centres=[(a+b)/2 for a,b in zip(r,r[1:])]
    x=s["x_chem_2"]
    edges=[face_density(x,centres,r,u[j],j) for j in (i,k)]
    binding=(s["Y_nuc_1"][i]+2*s["Y_nuc_2"][i])*D0_H2/(2*M_H)
    cells={j:dict(radius_cm=r[j],u_cm_s=u[j],mass_sun=s["m"][j]/M_SUN,
                  rho=rho[j-1]) for j in range(1,k+4)}
    row=dict(step=step,shell=k,T=s["T"][i],xH2=s["x_chem_2"][i],
             mach=frame["cv_mach"][i],p=p,width=width,other=other,other_width=span,
             compression=compression/L_SUN,viscous=visc/L_SUN,
             h2_lines=-v*frame["h2_line_net"][i]/L_SUN,
             h2_binding=v*rate(frame,"net",i)*D0_H2/L_SUN,
             h2_scale_erg=rho[i]*v*binding)
    for reconstruction in SCHEMES:
        faces=list(gravity_work(cells,halo,k+1,reconstruct=reconstruction))
        lo,hi=faces[k-2:k]
        if reconstruction==SCHEMES[0]:
            check_faces(s,frame,faces,k)
            row.update(turnover_s=-rho[i]*v/lo.rate,transport=hi.transport/L_SUN,
                       potential=hi.potential/L_SUN,inner_g_s=lo.rate,outer_g_s=hi.rate)
            original=lo.rate,hi.rate
        key=reconstruction.__name__
        row[key+"_inner"]=lo.rate/original[0]
        row[key+"_outer"]=hi.rate/original[1]
        row[key+"_gravity"]=hi.correction/L_SUN
        row[key+"_kinetic"]=kinetic(s,k,lo.rate,hi.rate)/L_SUN
        row[key+"_net_mass_g_s"]=lo.rate-hi.rate
        row[key+"_h2_adv"]=binding*fraction_transport(x[i],*edges,lo.rate,hi.rate)/L_SUN
    if not all(map(isfinite,row.values())):
        raise ValueError("Nonfinite upstream diagnostic")
    return row


def history(root,first,last,anchor,k):
    pin=root/"pin/prefix.sha256"
    pinned_provenance(root,pin,range(first,last+1))
    halo=tomllib.loads((root/"boundary.toml").read_text())["ext_halo"]
    cfg=tomllib.loads((root/"config.toml").read_text())
    h=cfg["hydro"]
    if not (h["compatible_gravity_work"] and h["gravity"]=="newtonian" and not h["hydrostatic"]
            and h["cq1"]==0 and cfg["mesh"]["mode"]=="eulerian" and cfg["mesh"]["geometry"]=="spherical"
            and cfg["convection"]["enabled"]):
        raise ValueError("Expected fixed spherical grid with compatible gravity and quadratic viscosity")
    previous=None
    for frame,step,state in checkpoint_frames(root,first,last):
        if frame["cv_Dmix"][k-1]!=0 or any(state["w"][k-1:k+1]):
            raise ValueError("Fraction budget requires zero mixing at both faces")
        row=sample(int(step["step"]),state,frame,h,halo,anchor,k)
        dt=float(step["dt_s"])
        yield dict(**row,dt_s=dt,
                   dx_saved=None if previous is None else row["xH2"]-previous["xH2"],
                   dx_trapezoid=None if previous is None else (drift(row)+drift(previous))*dt/2)
        previous=row


if __name__=="__main__":
    save(Path(sys.argv[2]),history(Path(sys.argv[1]),*map(int,sys.argv[3:])))
