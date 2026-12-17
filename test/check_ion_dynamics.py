"""Independent momentum and work balances for the moving 100-shell cloud."""
from pathlib import Path
import csv
import math
import sys
import tomllib

from check_ion_flow import STEPS, material, source, initial_inventory
from check_ion_motion import BASE, KB, EPS, G, digest, shell_volume, track
from check_ion_trbdf2 import SPECIES, numeric, rows, save
from compare_cloud_forces import halo_mass

FOUR=4*math.pi


def read(stream,n,i,N,dt):
    state=[]
    for k in range(1,101):
        r=numeric(next(stream))
        assert (r["step"],r["i"],r["N"],r["dt"],r["k"])==(n,i,N,dt,k)
        assert min(r["rho"],r["T"],r["pressure"])>0 and 0<=r["defect"]<=64*EPS
        if i:
            assert min(r[v] for v in SPECIES)>0
        r.update(material(r))
        state.append(r)
    return state


def geometry(frame):
    return [0.]+[a["r"] for a in frame],[0.]+[a["u"] for a in frame]


def tractions(hydro,L,R,low,high,rho,*,outer,match_flux=False):
    """Tensor viscosity at fixed geometry, with the imposed surface traction."""
    # Python's pow(x, 2) can differ from x*x by one ulp, magnified at
    # near-zero divergence. Match the Julia area products for the local
    # identity only. Retain the independent powers for momentum and work.
    l2,r2=(L*L,R*R) if match_flux else (L**2,R**2)
    div=(FOUR*r2*high-FOUR*l2*low)/shell_volume(L,R)
    shear=(high-low)/(R-L)-.5*(high/R+(low/L if L else high/R))
    q=0.
    if div<0 and shear<0:
        q=hydro["cqvis"]*rho*hydro["cq2"]*(hydro["av_zone"]*(R-L))**2*div*shear
    moment=FOUR*((L+R)/2)**3*q
    lo=moment/L if L else 0.
    hi=FOUR*R**2*q if outer else moment/R
    return lo,hi,div,shear


def audit(old,new,base,masses,halo,hydro,dt,loss=None,*,coupled=None,observe_face=None):
    n=len(old)
    r0,u0=geometry(old)
    r1,u1=geometry(new)
    v=[(a+b)/2 for a,b in zip(u0,u1)]
    mid=[(a+b)/2 for a,b in zip(r0,r1)]
    area=[FOUR/3*(a*a+a*b+b*b) for a,b in zip(r0,r1)]
    assert u1[-1]==u0[-1] and all(a+dt*b==c for a,b,c in zip(r0,v,r1))
    storage=[]
    pressure=[]
    stress=[]
    gravity=[]
    kinetic=[]
    momentum=[]
    material_err=[]
    thermal=[]
    local_bounds=[]
    face_bounds=[]
    radiation=[]
    for k,(a,b,m,ref) in enumerate(zip(old,new,masses,base,strict=True)):
        V=shell_volume(r1[k],r1[k+1])
        assert abs(b["rho"]*V/m-1)<=8*EPS
        assert all(abs(b[key]/ref[key]-1)<=64*EPS for key in ("H","D","He"))
        L,R=mid[k:k+2]
        low,high=v[k:k+2]
        args=hydro,L,R,low,high,.5*(a["rho"]+b["rho"])
        lo,hi,_,_=tractions(*args,outer=k+1==n)
        left,right,div,shear=tractions(*args,outer=k+1==n,match_flux=True)
        for key,value in (("lo",left),("hi",right)):
            assert math.isclose(value,b[key],rel_tol=64*EPS),(k,key,value,b[key],div,shear,low,high)
        heat=dt*(b["lo"]*low-b["hi"]*high)
        assert heat==b["heat"] and heat>=0
        p=.5*(a["pressure"]+b["pressure"])
        dv=dt*(area[k+1]*high-area[k]*low)/m
        assert dv==b["dv"]
        work=m*p*dv
        de=m*(b["energy"]-a["energy"])
        scale=m*ref["H"]*KB*a["T"]
        # The EOS tolerance applies to the rounded work-adjusted
        # target, so account for the two Float64 energy additions.
        rad=0. if loss is None else m*dt*loss[k]
        radiation.append(rad)
        bound=64*EPS*scale+2*m*(math.ulp(a["energy"])+math.ulp(b["energy"]))+4*EPS*(abs(work)+abs(heat)+abs(rad))
        if coupled:
            bound+=coupled*scale
        defect=abs(math.fsum((de,work,-heat,rad)))
        assert defect<=bound,(k,de,work,heat,rad,bound)
        local_bounds.append(bound)
        storage.append(de)
        material_err.append(defect/scale)
        thermal.append(scale)
        pressure.append(p)
        stress.append((lo,hi))
    for j in range(1,n):
        mu=.5*(masses[j-1]+masses[j])
        g=G*(math.fsum(masses[:j])/r0[j]/r1[j]+halo_mass(halo,mid[j])/mid[j]**2)
        dp=area[j]*(pressure[j-1]-pressure[j])
        visc=stress[j-1][1]-stress[j][0]
        if j==1:
            first=dict(pressure_accel=dp/mu,viscous_accel=visc/mu,gravity_accel=-g,
                       net_accel=(u1[j]-u0[j])/dt)
        defect=math.fsum((u1[j],-u0[j],dt*g,-dt*dp/mu,-dt*visc/mu))
        norm=abs(u1[j])+abs(u0[j])+dt*(g+(area[j]*(pressure[j-1]+pressure[j])
              +stress[j-1][1]+stress[j][0])/mu)
        if coupled:
            accel=new[j-1]["accel"]
            if j==1:
                first["radiation_accel"]=accel
            defect-=dt*accel
            norm+=dt*abs(accel)
        momentum.append(abs(defect)/norm)
        assert momentum[-1]<=320*EPS+(coupled or 0.),(j,defect,norm)
        if observe_face:
            observe_face(j,dt*dp/mu,-dt*g,dt*visc/mu,dt*accel if coupled else 0.)
        # The same norm also bounds both gross pressure tractions.
        # Allow 16 ulps for multiplying by the face displacement and
        # regrouping the pressure and stress work across the cut.
        face_bounds.append((336*EPS+(coupled or 0.))*mu*abs(v[j])*norm)
        # Discrete gravitational work on a dual face mass.
        gravity.append(mu*g*v[j]*dt)
        kinetic.append(mu*.5*(u1[j]-u0[j])*(u1[j]+u0[j]))
    # Cut inside the outer boundary of cell 16, including that cell's
    # outer traction and excluding the kinetic energy of its outer face.
    def ledger(end):
        boundary=dt*v[end]*(area[end]*pressure[end-1]+stress[end-1][1])
        terms=storage[:end]+kinetic[:end-1]+gravity[:end-1]+radiation[:end]+[boundary]
        if coupled:
            # The gas energy equation contains the radiation force work
            # from both faces. Remove the share already in kinetic energy.
            terms.extend(-dt*v[j]*new[j-1]["accel"]*.5*(masses[j-1]+masses[j])
                         for j in range(1,end))
        net=math.fsum(terms)
        bound=math.fsum(local_bounds[:end]+face_bounds[:end-1])+16*EPS*abs(boundary)
        assert abs(net)<=bound,(end,net,bound)
        return net/math.fsum(thermal[:end]),net/math.fsum(map(abs,terms)),boundary
    core,relative,work=ledger(16)
    whole,global_relative,outer=ledger(n)
    return dict(**first,energy=max(material_err),momentum=max(momentum),inner=core,
                inner_relative=relative,inner_boundary_erg=work,whole=whole,
                whole_relative=global_relative,outer_boundary_erg=outer,
                heat_erg=math.fsum(x["heat"] for x in new))


def history(folder,N,data,halo,hydro):
    with (folder/"profile.csv").open() as handle:
        stream=csv.DictReader(handle)
        base=old=read(stream,292,0,N,0.)
        ref=data[292][0]
        radii,u=geometry(base)
        assert radii==ref["r"] and u[1:]==ref["u"][1:] and abs(ref["u"][0])<sys.float_info.min
        masses=[]
        for j,a in enumerate(base):
            d=initial_inventory(ref,j)
            assert all(a[key]==d[key] for key in d.keys() & a.keys())
            assert a["nHm"]==a["nH2p"]==0.
            masses.append(a["rho"]*shell_volume(radii[j],radii[j+1]))
        reports=iter(rows(folder/"steps.csv"))
        elapsed=0.
        last=u[1]
        for n in STEPS:
            snap,duration=data[n]
            dt=duration/N
            for i in range(1,N+1):
                report=numeric(next(reports))
                assert (report["step"],report["i"],report["N"],report["dt"])==(n,i,N,dt)
                new=read(stream,n,i,N,dt)
                check=audit(old,new,base,masses,halo,hydro,dt)
                assert report["error"]<=256*EPS
                u=new[0]["u"]
                assert (report["u"],report["rad"],report["central_T"])==(u,new[0]["r"],new[0]["T"])
                turn=elapsed+dt*last/(last-u) if last*u<0 else None
                last=u
                elapsed+=dt
                mapped=track(snap,masses[0]) if i==N else (None,None)
                yield dict(N=N,step=n,i=i,elapsed=elapsed,dt=dt,iter=int(report["iter"]),
                           builds=int(report["builds"]),r=new[0]["r"],u=u,turn=turn,
                           ref_r=mapped[0],ref_u=mapped[1],central_T=new[0]["T"],
                           central_mp=new[0]["mp"],front_T=new[13]["T"],
                           front_h2=new[13]["h2"],**check),new
                old=new
        assert next(stream,None) is None and next(reports,None) is None


def study(series,root,trials,out,levels):
    boundary=root/"boundary.toml"
    assert digest(boundary)==tomllib.loads((BASE/"contract.toml").read_text())["run"]["boundary.toml"]
    halo=tomllib.loads(boundary.read_text())["ext_halo"]
    data=source(series)
    from check_ion_flow import snapshot,mixed_contract
    _,contract=mixed_contract(200)
    hydro=snapshot(series/"checkpoint-292",contract).config["hydro"]
    assert hydro["gravity"]=="newtonian" and hydro["cq1"]==0
    totals=[]
    times=[]
    comparisons=[]
    crossings=[]
    previous={}
    for N in levels:
        records=[]
        endpoints={}
        for point,profile in history(trials/str(N),N,data,halo,hydro):
            records.append(point)
            if point["i"]==N:
                endpoints[point["step"]]=profile
        turns=[p["turn"] for p in records if p["turn"] is not None]
        for p in records:
            if p["turn"] is not None:
                crossings.append(dict(N=N,step=p["step"],i=p["i"],direction="in" if p["u"]<0 else "out",
                                      lower=p["elapsed"]-p["dt"],zero=p["turn"],upper=p["elapsed"]))
        final=records[-1]
        peak={k:max(abs(p[k]) for p in records) for k in
              ("momentum","energy","inner","inner_relative","whole","whole_relative")}
        totals.append(dict(N=N,steps=len(records),iterations=sum(p["iter"] for p in records),
                        builds=sum(p["builds"] for p in records),turns=len(turns),
                        final_u=final["u"],final_r=final["r"],central_T=final["central_T"],
                        heat=math.fsum(p["heat_erg"] for p in records),**peak))
        if previous:
            for key in ("r","u","T","pressure","h2","mp"):
                differences=[(abs(a[key]-b[key])/(b[key] if key in ("r","pressure","T") else 1),
                             n,k) for n in STEPS for k,(a,b) in enumerate(zip(previous[n],endpoints[n]),1)]
                error,n,k=max(differences)
                comparisons.append(dict(N=N,field=key,peak=error,step=n,k=k))
        previous=endpoints
        times.extend(records)
    out.mkdir()
    initial=numeric(rows(trials/str(levels[0])/"profile.csv")[0])
    mass=initial["rho"]*shell_volume(0.,initial["r"])
    save(out/"start.csv",[dict(mass=mass,r=initial["r"],u=initial["u"],T=initial["T"])])
    save(out/"summary.csv",totals)
    save(out/"history.csv",times)
    if crossings:
        save(out/"turns.csv",crossings)
    if comparisons:
        save(out/"refinement.csv",comparisons)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<6:
        raise SystemExit("Expected SERIES ROOT TRIALS NEW_OUT LEVELS...")
    study(*map(Path,sys.argv[1:5]),list(map(int,sys.argv[5:])))
