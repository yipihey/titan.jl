"""Audit a managed ABN02 inflow against its archived Figure 2 inputs.

Write one row per positive face. Gas and DM masses are in solar masses.
Accelerations have outward positive sign. The prescribed outer boundary
has no independent momentum row. Optional later steps check gravity only.
"""
import argparse
from bisect import bisect_left
import csv
import json
from itertools import pairwise
import math
from pathlib import Path
import sys
import tomllib

from abn02_density import PC_CM, M_SUN, particles_in_shell, samples, shell_particles, source_profile
from compare_cloud_forces import G, check_gravity, halo_mass, snapshot
from compare_cloud_states import shell_volume

# SI definitions of eV and c, expressed in erg and cm/s.
GEV_G = 1e9 * 1.602176634e-12 / 2.99792458e10**2
A_RAD = 4*5.670374419e-5/2.99792458e10


def verify(name, value, expected, scale=None):
    # Allow 512 Float64 spacings for unit conversions, log interpolation,
    # differencing, and summation across all 37 knots. Scale signed flows
    # by their profile maximum to accommodate zero crossings.
    if not math.isfinite(value) or not math.isfinite(expected) or (
            abs(value-expected) > 512*math.ulp(expected if scale is None else scale)):
        raise ValueError(f"{name} differs: {value} vs {expected}")


def check_halo(table, data):
    """Independent shell theorem check, including exterior shells in Phi."""
    r = [10**x*PC_CM for x,y in data]
    rho = [10**y*GEV_G for x,y in data]
    if len(r)<2 or not all(b>a>0 for a,b in pairwise(r)):
        raise ValueError("Expected strictly increasing halo radii")
    halo = dict(r_tab=r,rho_tab=rho)
    for key in halo:
        for actual,want in zip(table[key],halo[key],strict=True):
            verify(key,actual,want)
    # Integrate 4π rho(s) s ds outside each knot via density divided by s.
    exterior = []
    for i,alpha in enumerate(table["alpha"]):
        a,b = r[i:i+2]
        verify("slope",alpha,math.log(rho[i+1]/rho[i])/math.log(b/a))
        exterior.append(shell_particles(a,b,rho[i]/a,rho[i+1]/b))
    if len(exterior)!=len(r)-1:
        raise ValueError("Missing halo segments")
    for i,(radius,m,phi) in enumerate(zip(r,table["m_tab"],table["phi_tab"],strict=True)):
        mass = halo_mass(halo,radius)
        verify("halo mass",m,mass)
        verify("halo potential",phi,-G*(mass/radius+math.fsum(exterior[i:])))
    return halo


def interpolate(curve,x):
    if x<=curve[0][0]:
        return curve[0][1]
    if x>curve[-1][0]:
        raise ValueError("Outside tabulated cloud")
    i = bisect_left(curve,(x,))
    a,b = curve[i-1]
    c,d = curve[i]
    return b+(x-a)*(d-b)/(c-a)


def support_join(root,mass):
    args = json.loads((root/"provenance.json").read_text())["args"]
    values = [arg.split("=",1)[1] if "=" in arg else args[i+1]
              for i,arg in enumerate(args) if arg.split("=",1)[0]=="--support-msun"]
    if not values:
        return 0
    request = float(values[-1])
    i = bisect_left(mass,request*M_SUN)
    if not 0<i<len(mass)-1:
        raise ValueError("Invalid core match")
    return i


def red_envelope(density,m,pc):
    """Reintegrate the plotted number density using the four red extrema.

    Use the original panel D/E abscissas independently of the Julia
    extremum finder. Integrate in cgs with a separately solved power
    on each interval, retaining all original density knots.
    """
    start = density[1][0]
    radius = 10**start*PC_CM
    profile = [(radius,10**interpolate(m,start)*M_SUN/shell_volume(0,radius))]
    radii = [(y,x) for x,y in m]
    for target in (2.34273,2.96513,3.52458,3.84614,interpolate(m,math.log10(pc))):
        end = interpolate(radii,target)
        if not start<end<=density[-1][0]:
            raise ValueError("Red fit outside landmark range")
        knots = [(x,y) for x,y in density if start<x<end]+[(end,interpolate(density,end))]
        base = interpolate(density,start)
        def trial(power):
            return profile+[(10**x*PC_CM,profile[-1][1]*10**((y-base)*power)) for x,y in knots]
        def mass(power):
            rows = trial(power)
            return particles_in_shell(0,rows[-1][0],rows)/M_SUN
        lo,hi = 0.,1.
        if mass(lo)<=10**target:
            raise ValueError("No decreasing density at red landmark")
        while mass(hi)>10**target:
            hi *= 2
            if not math.isfinite(hi):
                raise ValueError("No red mass bracket")
        while math.nextafter(lo,hi)<hi:
            mid = (lo+hi)/2
            if mass(mid)>10**target:
                lo = mid
            else:
                hi = mid
        verify("mass landmark",mass(hi),10**target)
        profile = trial(hi)
        start = end
    verify("outer radius",profile[-1][0],pc*PC_CM)
    profile[-1] = (pc*PC_CM,profile[-1][1])
    return profile


def audit(root,later=()):
    args = json.loads((root/"provenance.json").read_text())["args"]
    red = args[:2]==["run","eulerian"]
    path = source_profile(root,red=red)
    bc = tomllib.loads((root/"boundary.toml").read_text())
    halo = check_halo(bc["ext_halo"],samples(path,"dm_z19_r"))
    snap = snapshot(root,0)
    check_gravity(snap,halo)
    for step in later:
        check_gravity(snapshot(root,step),halo)
    s = snap.state
    m,v,t,x = (samples(path,name) for name in ("M_r","vr_M","T_M","fH2_M"))
    # Reconstruct the red plateau from the initial flat part of A and
    # the mass at that radius in B. No power-law continuation at large M.
    if red:
        density = samples(path,"n_r")
        edge = next(i for i,(_,y) in enumerate(density) if y!=density[0][1])-1
        lr = density[edge][0]
        rc,mc = 10**lr,10**interpolate(m,lr)
    else:
        rc,mc = (10**z for z in m[0])
    fit = red_envelope(density,m,s["r"][-1]/PC_CM) if red and "--red-density" in args else None
    def sample(curve,logmass):
        return interpolate(curve,min(logmass,curve[-1][0]))
    rv = rc*(10**v[0][0]/mc)**(1/3)
    if red:
        rv=rc
    speed_at_join = interpolate(v,math.log10(mc)) if red else v[0][1]
    join = support_join(root,s["m"])
    if join:
        # The fitted profile keeps the join and exterior fixed. Integrate
        # mass from shell densities, including the partial shell at the
        # innermost measured velocity. Check the fitted pressure separately.
        anchor = 10**v[0][0]*M_SUN
        j = bisect_left(s["m"],anchor)
        inside = (anchor-math.fsum(snap.mass[:j-1]))/s["rho"][j-1]
        rv = math.cbrt(s["r"][j-1]**3+3*inside/(4*math.pi))/PC_CM
    X = snap.config["microphysics"]["x_primordial"]
    cmb = 2.725*(1+19)
    if not (s["m"][0]==s["r"][0]==s["u"][0]==snap.config["mesh"]["inner_mass"]==0
            and all(w==0 for w in s["w"]) and bc["outer_kind"]=="inflow"
            and bc["rad_outer"]=="cmb" and snap.config["radiation"]["ngroups"]==6):
        raise ValueError("Expected regular ABN02 cloud with six radiation groups")
    verify("CMB",snap.config["radiation"]["t_cmb"],cmb)
    verify("outer CMB",bc["T_rad_outer"],cmb)
    speed = max(abs(y) for _,y in v)*1e5
    prev = 0.
    for i,r in enumerate(s["r"][1:],1):
        pc = r/PC_CM
        gas = mc*(pc/rc)**3 if pc<=rc else 10**interpolate(m,math.log10(pc))
        if fit and pc>rc:
            gas = particles_in_shell(0,r,fit)/M_SUN
        if i<join:
            gas = math.fsum(snap.mass[:i])/M_SUN
        u = 1e5*(speed_at_join*pc/rv if pc<=rv else sample(v,math.log10(gas)))
        verify("gas mass",s["m"][i],gas*M_SUN)
        verify("shell mass",snap.mass[i-1],(gas-prev)*M_SUN)
        verify("velocity",s["u"][i],u,speed)
        midpoint = math.log10(max((gas+prev)/2,mc if red else 0.0))
        verify("temperature",s["T"][i-1],10**sample(t,midpoint))
        h2 = 10**sample(x,midpoint)/X
        # Red recombination depends on the atomic model. Check the
        # seed range and D coupling without claiming an independent rate.
        hp = s["x_chem_1"][i-1] if red else 1e-4
        if red and not 1e-10<=hp<=2e-4:
            raise ValueError("Invalid red recombination seed")
        for j,want in enumerate((hp,h2,1e-10,1e-14,hp,1e-5),1):
            verify("species",s[f"x_chem_{j}"][i-1],want)
        verify("CMB energy",math.fsum(s["E"][6*(i-1):6*i]),A_RAD*cmb**4)
        verify("CMB flux",math.fsum(s["F"][6*i:6*(i+1)]),-4/3*u*A_RAD*cmb**4,speed*A_RAD*cmb**4)
        dm = halo_mass(halo,r)
        interior = i<len(s["rho"])
        g = -G*(gas*M_SUN+dm)/r**2
        pressure = snap.frame["mom_pressure"][i-1] if interior else None
        yield dict(face=i,r_pc=pc,gas_msun=gas,dm_msun=dm/M_SUN,dm_fraction=dm/(gas*M_SUN+dm),
                   u_cm_s=u,g_gas_cm_s2=-G*gas*M_SUN/r**2,g_dm_cm_s2=-G*dm/r**2,
                   pressure_cm_s2=pressure,support=pressure/abs(g) if interior else None,
                   net_cm_s2=snap.frame["mom_net"][i-1] if interior else None)
        prev = gas
    verify("outer velocity",bc["u_outer"],u,speed)
    verify("outer temperature",bc["T_outer"],10**sample(t,math.log10(gas)))
    if fit:
        rho = fit[-1][1]
    elif pc<=rc:
        rho = mc*M_SUN/shell_volume(0.,rc*PC_CM)
    else:
        i = bisect_left([10**a for a,b in m],pc)
        a,b = m[i-1]
        c,d = m[i]
        rho = (d-b)/(c-a)*gas*M_SUN/(4*math.pi*r**3)
    verify("outer density",bc["rho_outer"],rho)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("later",nargs="*",type=int)
    args = parser.parse_args()
    rows = list(audit(args.run,args.later))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
