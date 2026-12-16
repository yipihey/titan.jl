"""Independent fixed-grid checks of the momentum and velocity budgets.

Input tables come from mixed_support.jl. Shell and face indices in outputs
start at one. Face k is the outer boundary of shell k.
"""
from itertools import groupby
from pathlib import Path
import math
import sys
import tomllib

from check_ir_mixed_trial import mixed_contract
from check_scatter_window import clock, clock_after, digest, rows, save, snapshot
from compare_cloud_forces import G, halo_mass
from compare_cloud_states import shell_volume


def reconstruct(values, coordinates, i, x):
    """van Leer interpolation in radius, flat on extrema and boundary cells."""
    if i == 0 or i == len(values)-1:
        return values[i]
    a = (values[i]-values[i-1])/(coordinates[i]-coordinates[i-1])
    b = (values[i+1]-values[i])/(coordinates[i+1]-coordinates[i])
    if a*b <= 0:
        return values[i]
    return values[i]+(2*a*b/(a+b))*(x-coordinates[i])


def fluxes(s, boundary):
    u,r,rho = s["u"],s["r"],s["rho"]
    assert r[0] == 0 and boundary["outer_kind"]=="inflow"
    assert len(r) == len(u) == len(rho)+1
    centres = [(a+b)/2 for a,b in zip(r,r[1:])]
    flow = [0.]
    for i,v in enumerate(u[1:-1],1):
        density = reconstruct(rho,centres,i-1 if v>=0 else i,r[i])
        flow.append(4*math.pi*r[i]*r[i]*v*density)
    outer = boundary["rho_outer"] if u[-1]<0 else rho[-1]
    flow.append(4*math.pi*r[-1]*r[-1]*u[-1]*outer)
    dual_flow = [(a+b)/2 for a,b in zip(flow,flow[1:])]
    advect = [reconstruct(u,r,i if v>=0 else i+1,centres[i]) for i,v in enumerate(dual_flow)]
    return flow,dual_flow,advect


def inspect(s, boundary, faces):
    r,u = s["r"],s["u"]
    flow,dual,advect = fluxes(s,boundary)
    masses = [rho*shell_volume(a,b) for rho,a,b in zip(s["rho"],r[:-1],r[1:],strict=True)]
    assert len(faces)==len(masses)-1
    gravity_error = closure_error = mass_error = 0.
    for j,f in enumerate(faces,1):
        assert f["face"]==j and f["radius_cm"]==r[j] and f["u_cm_s"]==u[j]
        assert f["cs"]>0 and f["cs_right"]>0
        if j>1:
            prev=faces[j-2]
            for key in ("cs","p","pt"):
                assert f[key]==prev[key+"_right"]
        m=(masses[j-1]+masses[j])/2
        assert f["dual_g"]==m and f["flow"]==flow[j]
        assert f["left"]==dual[j-1] and f["right"]==dual[j]
        assert f["ul"]==advect[j-1] and f["ur"]==advect[j]
        # Derive mass growth independently from the two bounding fluxes.
        # Cancellation is measured on the scale of the contributing fluxes.
        dm=(flow[j-1]-flow[j+1])/2
        span=sum(abs(v) for v in flow[j-1:j+2])
        assert abs(dm-f["dual_g_s"])<=4*math.ulp(span)
        assert f["mass_term"]==-u[j]*f["dual_g_s"]/m
        assert f["du_dt"]==f["momentum_per_mass"]+f["mass_term"]
        adv=(dual[j-1]*advect[j-1]-dual[j]*advect[j])/m
        assert adv==f["advection"]
        area=4*math.pi*r[j]*r[j]
        pressure=area*((f["p"]+f["pt"])-(f["p_right"]+f["pt_right"]))/m
        assert pressure==f["pressure"]
        assert f["gravity"]==-G*(s["m"][j]+f["halo"])/(r[j]*r[j])
        gas=math.fsum(masses[:j])
        halo=halo_mass(boundary["ext_halo"],r[j])
        mass_error=max(mass_error,abs(gas-s["m"][j])/gas)
        g=G*(gas+halo)/(r[j]*r[j])
        gravity_error=max(gravity_error,abs(g+f["gravity"])/g)
        terms=(adv,pressure,f["radiation"],f["viscosity"],f["gravity"])
        err=abs(math.fsum(terms)-f["momentum_per_mass"])
        closure_error=max(closure_error,err/math.fsum(map(abs,terms)))
        # Compare accelerations rounded separately to the assembled sum.
        assert err<=16*math.ulp(math.fsum(map(abs,terms)))
    # The native cumulative sum uses at most one addition per shell.
    # Include the independent halo quadrature and mass-to-force conversion.
    assert max(gravity_error,mass_error)<=(len(masses)+16)*sys.float_info.epsilon
    return dict(mass_error=mass_error,gravity_error=gravity_error,closure_error=closure_error)


def ratios(f):
    g=-f["gravity"]
    assert g>0
    return dict(pressure=f["pressure"]/g,radiation=f["radiation"]/g,
                viscosity=f["viscosity"]/g,advection=f["advection"]/g,
                static=math.fsum((f["pressure"],f["radiation"],-g))/g,
                momentum=f["momentum_per_mass"]/g,mass_term=f["mass_term"]/g,
                velocity=f["du_dt"]/g)


def uniform_sphere(a,b):
    """Continuum-normalized discrete forces at radius one, neighbours a,b.

    Separate manufactured tests: uniform homologous infall u=H*r and
    a static uniform sphere with exact volume-averaged quadratic P.
    """
    def moment(x,y):
        return (3/5)*(y**5-x**5)/(y**3-x**3)
    volume=b**3-a**3
    transport=1.5*((1+b**3)*(1+b)-(1+a**3)*(1+a))/volume-3
    pressure=3*(moment(1,b)-moment(a,1))/volume
    return transport,pressure


def manufactured(grid):
    # Use H=-1, density one and 2*pi*G/3=1 in dimensionless units.
    # Exclude the last interior face where inflow reconstruction is flat.
    r=[x/grid[1] for x in grid]
    u=[-x for x in r]
    _,dual,v=fluxes(dict(r=r,u=u,rho=[1.]*(len(r)-1)),
                    dict(outer_kind="inflow",rho_outer=1.))
    volumes=[shell_volume(a,b) for a,b in zip(r,r[1:])]
    # Drop the constant pressure, which cancels between adjacent shells.
    p=[-4*math.pi*(b**5-a**5)/(5*vol) for a,b,vol in zip(r,r[1:],volumes)]
    for i in range(1,len(r)-2):
        m=(volumes[i-1]+volumes[i])/2
        c,h=uniform_sphere(r[i-1]/r[i],r[i+1]/r[i])
        transport=(dual[i-1]*(v[i-1]-u[i])-dual[i]*(v[i]-u[i]))/m
        force=4*math.pi*r[i]**2*(p[i-1]-p[i])/m
        # Two successive differences magnify roundoff by O((r/dr)^2).
        dr=min(r[i]-r[i-1],r[i+1]-r[i])
        tol=64*sys.float_info.epsilon*(r[i]/dr)**2
        assert abs((dual[i-1]-dual[i])/m-3)<tol
        assert abs(transport/r[i]+c)<tol and abs(force/(2*r[i])-h)<tol


def central_difference(faces):
    f1,f2=faces[:2]
    r1,r2,r3=[f["radius_cm"] for f in faces[:3]]
    c1,h1=uniform_sphere(0.,r2/r1)
    c2,h2=uniform_sphere(r1/r2,r3/r2)
    def infall(f):
        assert f["u_cm_s"]<0
        return f["u_cm_s"]**2/(-f["gravity"]*f["radius_cm"])
    a,b=ratios(f1),ratios(f2)
    measured=a["pressure"]-b["pressure"]
    # The analytic transport coefficients assume the inward stencil.
    # Across a turnaround the outer donor switches, and division by
    # u² is undefined at rest. Retain the actual force differences.
    if max(f1["u_cm_s"],f2["u_cm_s"])>=0:
        return dict(C1=None,C2=None,hydro1=h1,hydro2=h2,
                    observed1=None,observed2=None,slope_ratio=None,
                    pressure_gap=measured,predicted_gap=None,
                    remainder=None,velocity_gap=a["velocity"]-b["velocity"])
    x,y=infall(f1),infall(f2)
    estimate=c1*x-c2*y
    return dict(C1=c1,C2=c2,hydro1=h1,hydro2=h2,
                observed1=-(a["advection"]+a["mass_term"])/x,
                observed2=-(b["advection"]+b["mass_term"])/y,
                slope_ratio=(f1["u_cm_s"]/r1)/(f2["u_cm_s"]/r2),
                pressure_gap=measured,predicted_gap=estimate,
                remainder=measured-estimate,velocity_gap=a["velocity"]-b["velocity"])


def verified(origin,series,path,boundary,*,refinement=None):
    if refinement is None:
        initial,contract=mixed_contract(origin)
    else:
        parent,reference,parts,previous=refinement
        initial,contract=mixed_contract(parent,reference,parts,restart=(origin,previous))
    manufactured(initial.state["r"])
    manufactured(list(range(33)))
    manufactured([0.,1.,1.1,1.3,2.5,4.,4.1,5.])
    stages={int(t["step"]):t for t in rows(series/"steps.csv")}
    files=rows(path/"sources.csv")
    previous=None
    groups=groupby(rows(path/"faces.csv"),key=lambda r:int(r["step"]))
    for (n,group),record in zip(groups,files,strict=True):
        folder=series/f"checkpoint-{n}"
        assert n==int(record["step"])
        assert digest(folder/"stream.h5")==record["checkpoint"]
        snap=snapshot(folder,contract)
        assert snap.state["u"][0]==float(record["origin_u"]) and snap.state["m"][0]==float(record["origin_m"])
        time=clock(stages[n])
        dt=float(stages[n]["dt"])
        assert snap.config==initial.config and time==(snap.time,snap.time_lo)
        assert snap.state["r"]==initial.state["r"] and dt>0
        faces=[{name:float(v) for name,v in r.items()} for r in group]
        assert all((f["time_s"],f["time_lo_s"])==time and f["dt"]==dt for f in faces)
        errors=inspect(snap.state,boundary,faces)
        first=faces[0]
        s=snap.state
        # A sonic crossing and the slow central region are descriptive
        # brackets on this grid. Neither alone defines a stellar surface.
        def core(limit):
            return next((j for j,f in enumerate(faces)
                         if abs(f["u_cm_s"])>=limit*f["cs"]),len(faces))
        sub=core(1.)
        slow=core(.1)
        freefall=math.sqrt(3*math.pi/(32*G*s["rho"][0]))
        central=dict(step=n,dt=dt,T=s["T"][0],rho=s["rho"][0],
            h2=s["x_chem_2"][0],hp=s["x_chem_1"][0],tff_s=freefall,
            t_rho_s=None,
            slow=slow,subsonic=sub,sub_radius=s["r"][sub],sub_mass=s["m"][sub],
            u=first["u_cm_s"],mach=abs(first["u_cm_s"])/first["cs"],
            du_dt=first["du_dt"],g=-first["gravity"],**ratios(first),
            **central_difference(faces),**errors)
        if first["flow"]:
            central["t_rho_s"]=-s["m"][1]/first["flow"]
        if previous is not None:
            step,prior,prev=previous
            assert step+1==n and clock_after(prior,dt)==time
            central["secant"]=(first["u_cm_s"]-prev["u_cm_s"])/dt
            central["endpoint_mean"]=(prev["du_dt"]+first["du_dt"])/2
        else:
            central.update(secant=None,endpoint_mean=None)
        previous=n,time,first
        yield central,faces


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected ORIGIN SERIES TABLES BOUNDARY_TOML OUT_CSV")
    boundary=tomllib.loads(Path(sys.argv[4]).read_text())
    data=verified(int(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),boundary)
    save(Path(sys.argv[5]),[r for r,_ in data])
