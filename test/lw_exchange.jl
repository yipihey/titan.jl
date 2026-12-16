# Local fixed-temperature experiment, no propagation or stellar source.
include("lw_shell_pulse.jl")
module ArchiveLW
include("check_lw_slab.jl")
end
using Titan.Constants: C_LIGHT, EV_ERG, H_PLANCK
import Titan.AtomicData: h2_lw_shield

function slab_constants(x)
    g=x.pt.g_lw
    bandwidth=(x.pt.hi_ev[g]-x.pt.lo_ev[g])*EV_ERG/H_PLANCK
    @assert bandwidth==ArchiveLW.MGLWDNU[]
    C=1.38e-12*C_LIGHT/(4π*1e-21*bandwidth)
    _,J,J0=ArchiveLW.mg_fshJ(x.interval[2],x.T)
    cost=C_LIGHT/(C*J0)
    legacy=bandwidth/(1.1e8*J0)
    gas=legacy*ArchiveLW.mg_fgas(J0)
    @assert 0<gas<min(cost,legacy) && isapprox(gas,4.88*EV_ERG;rtol=8eps())
    (;C,cost,legacy,gas,transmission=J/J0)
end

# Z is the incident-equivalent excess. Its local energy density after
# the fixed overlying slab is Z * transmission. Eliminate Z implicitly,
# keeping its derivative with respect to the trial H₂ density.
function exchange_step(x,cols,prior,Z,slab,deplete)
    Cell.validate(x,cols,prior,64eps())
    dt,outer,width=x.interval
    g=x.pt.g_lw
    column=LWShellMean.Column
    function residual(y)
        m=y[3]
        f=h2_lw_shield(column(outer,width*m),x.T)
        k=slab.C*f
        loss=dt*k*m*slab.cost/slab.transmission
        z=deplete ? Z/(1+loss) : Z
        E=convert(Vector{typeof(z)},collect(x.E))
        E[g]+=z
        state=merge(x,(;E))
        r=Cell.residual(state,cols,prior,y;column)
        (;r...,state,z,k)
    end
    r=MI.invert(residual,Cell.densities(x.d),64eps())
    err=flux_error(r.state,prior,r;column)
    d=r.d
    eq=Net.equilibrium_constants(x.T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
    rate(E)=Net._neutral_h2(x.T,d,d.nH,d.ne,eq,E,x.pt,column(outer,width*d.nH2),
                            r.ions.Btot,Float64).R_H2_lw
    # Cancel the thermal reverse rate at identical gas composition.
    events=(rate(x.E)-rate(r.state.E))*dt
    @assert isapprox(events,r.k*r.z*d.nH2*dt;rtol=32eps())
    (;r,err,events)
end

function exchange_series(path,input,slab,mode,start,N,deplete)
    (;x,d,prior,dt,cols)=input
    Z=start
    for step in 1:N
        state=merge(x,(;d,interval=(dt/N,x.interval[2],x.interval[3])))
        (;r,err,events)=exchange_step(state,cols,prior,Z,slab,deplete)
        d=r.d
        prior=Cell.ion_pair(r.ions)
        Z=r.z
        Experiment.append_row(joinpath(path,"results.csv"),(;mode,deplete=Int(deplete),N,step,
            Z,events,hd_events=r.k*Z*d.nHD*(dt/N),deposited=events*slab.gas,
            fluorescent=events*(slab.cost-slab.gas),d.nH,d.ne,d.nH2,d.nHp,d.nD,d.nDp,
            d.nHD,d.nHe,d.nHep,d.nHepp,prior...,r.iter,err=maximum(abs,r.defects),err...))
    end
end

function exchange(path)
    mkdir(path)
    input=illumination_input(path)
    (;x,dt,tol,change)=input
    slab=slab_constants(x)
    baseline=x.E[x.pt.g_lw]
    limit=tol/(dt*slab.C)-baseline
    @assert 0<limit<change
    Experiment.append_row(joinpath(path,"slab.csv"),(;slab...,baseline,limit,tol,
        outer=x.interval[2],width=x.interval[3]))
    for (mode,start) in ((:limit,limit),(:pulse,change)), deplete in (false,true),
            N in (1,2,4,8,16,32,64,128,256)
        exchange_series(path,input,slab,mode,start,N,deplete)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && exchange(only(ARGS))
