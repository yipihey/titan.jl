# Offline test of the v1 positive-ion sum. Keep actual free electrons,
# molecular inventories and excitation spectrum identical in both laws.
include("ion_stiffness.jl")

struct TraceSum
    name::Symbol
    model::PublishedH2p
end

# The old mixture counted H₂⁺ in ne, but not in the sum over positive
# ions in f_coulomb. Vary ONLY that choice, holding D and Li unchanged.
function trace_shift(x,r)
    y=IE.inventory(x,r)
    p=plasma(r.T*exp(x[7]),y.e*r.nH_tot*exp(x[8]))
    -y.mp*(F.f_ii_pc00(p.ge)+F.f_ie_pc00(p.ge,p.rs,p.xr,1.))
end

IE.potential(x,r,m::TraceSum,v=nothing)=IE.potential(x,r,m.model,v)+trace_shift(x,r)

function IE.material(x,r,m::TraceSum,v=nothing)
    s=IE.material(x,r,m.model,v)
    g=AD.gradient(z->trace_shift(z,r),x)
    scale=r.nH_tot*K_BOLTZ*s.T
    (;s...,u=s.u-scale*g[7]/r.rho,p=s.p+scale*g[8])
end

function compress(r,m,v,state,h)
    # Differential first law, tested by solving the *energy* problem
    # on both sides, including the chemical response of the mixture.
    function solve(q)
        b=shifted(r,state.T,r.rho*exp(q),state.u+q*state.p/r.rho)
        x=copy(state.x)
        x[7]=0.
        IE.solve(b,m;volumes=v,initial=x,tol=1e-12)
    end
    a,b=solve(-h),solve(h)
    (;h,gamma=(b.p-a.p)/(2h*state.p),slope=(b.gas.mp-a.gas.mp)/(2h))
end

function record_state(out,id,r,m,v,state)
    scale=r.nH_tot*K_BOLTZ*state.T
    a=state.gas
    p=plasma(state.T,r.nH_tot*a.e)
    @assert abs(state.pressure_error)<1e-11 && state.err<=1e-11
    # Check the trace shift against a pair of calls to Titan's full
    # Coulomb routine with only the singly charged count changed.
    z=F.empty_heavy_ions(Float64)
    function coulomb(mp)
        n=r.nH_tot
        F.f_coulomb(n*a.e,n*a.hp,n*a.hep,n*a.hepp,z,state.T;n_extra1=n*mp+r.nDp)
    end
    shift=trace_shift(state.x,r)
    @assert abs(shift-(coulomb(0.)-coulomb(a.mp))/scale)<=64eps()*max(1.,abs(shift))
    if id.phase===:scan || (id.phase===:core && id.k<=2)
        for h in (2.5e-5,1.25e-5)
            diff=compress(r,m,v,state,h)
            Experiment.append_row(out*".check",(;id...,sum=m.name,dissolve=has_penalty(v),diff...))
        end
    end
    Experiment.append_row(out,(;id...,sum=m.name,dissolve=has_penalty(v),rho=r.rho,T=state.T,
        P=state.p,u=state.u,Hp=a.hp,H=a.h,H2=2a.m,Hm=a.hm,H2p=2a.mp,e=a.e,
        p.rs,p.t,p.ge,shift,state.cv,state.chi_T,state.chi_rho,state.gamma,state.err,
        state.pressure_error,state.energy_error))
end

function trial(levels,table,targets,ref,out)
    @assert !ispath(out) && !ispath(out*".check")
    m=published(table,levels)
    for model in (m,TraceSum(:trace,m)), v in VOLUMES
        for line in readlines(ref)[2:end]
            radius,T,_,_,e,_=parse.(Float64,split(line,','))
            T>=5040 || continue
            r=pure_input(3*M_H/(4π*(radius*A_BOHR)^3),T,e*EV_ERG/M_H)
            id=(;step=0,k=0,radius,T0=T)
            y=IE.solve(r,model;volumes=v,fixed_T=true)
            record_state(out,(;id...,phase=:temperature),r,model,v,y)
            b=IE.solve(r,model;volumes=v,initial=y.x)
            record_state(out,(;id...,phase=:energy),r,model,v,b)
        end
        for T in 12500.:125.:22500.
            radius=2.6
            r=pure_input(3*M_H/(4π*(radius*A_BOHR)^3),T,0.)
            y=IE.solve(r,model;volumes=v,fixed_T=true)
            record_state(out,(;step=0,k=0,radius,T0=T,phase=:scan),r,model,v,y)
        end
        for line in readlines(targets)[2:end]
            r=target(line)
            r.k<=13 || continue
            gas=gas_input(r)
            y=IE.solve(gas,model;volumes=v)
            record_state(out,(;step=r.step,k=r.k,radius=0.,T0=r.T,phase=:core),gas,model,v,y)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && trial(ARGS...)
