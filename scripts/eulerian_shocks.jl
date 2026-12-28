# Compare velocity reconstructions with nonzero mass transport.
using Test, Titan, Titan.Constants, Titan.Residuals, Titan.MeshMotion
using Titan.Driver, Titan.EnergyLedger
include(joinpath(@__DIR__,"..","test","noh.jl"))
include(joinpath(@__DIR__,"..","test","_sod_exact.jl"))

function sod_metrics(nz)
    iseven(nz) || error("Place the initial discontinuity on a face")
    cfg = TitanConfig(
        mesh = MeshConfig(geometry=:planar,mode=:eulerian,regular_centre=false),
        hydro = HydroConfig(gravity=:none),
        radiation = RadiationConfig(enabled=false),
        microphysics = MicrophysicsConfig(eos=:ideal,gamma_ideal=1.4,mu_ideal=K_BOLTZ/M_H,
            kinetics=:none,include_deuterium=false,include_h2_ali=false,
            include_nucnet=false,include_neutrinos=false),
        convection = ConvectionConfig(enabled=false),
        solver = SolverConfig(integrator=:trbdf2,dt_init=0.2/nz,dt_min=1e-9,
            dt_max=1/nz,t_stop=0.2,max_steps=10*nz,newton_tol=1e-9,dterr_rtol=0.02,
            use_krylov=false))
    st = SimState(nz,cfg)
    st.r .= range(0.,1.,length=nz+1)
    dx = diff(st.r)
    x = st.r[1:end-1] .+ dx./2
    st.rho .= ifelse.(x .< 0.5,1.,0.125)
    st.T .= ifelse.(x .< 0.5,1.,0.1) ./ st.rho
    st.m .= [0.; cumsum(st.rho .* dx)]
    bc = BoundarySpec(inner_kind=:wall,outer_kind=:wall)
    E0 = energy_snapshot(st,cfg).E_tot
    M0 = sum(st.rho .* dx)
    reason,_ = run!(st,cfg,bc)
    reason == :t_stop || error("Sod stopped at $(st.time) with $reason")
    @assert st.time == 0.2
    ref = [_sod_exact(xi,st.time) for xi in x]
    rel(a,b) = sum(abs.(a.-b).*dx)/sum(abs.(b).*dx)
    drho = rel(st.rho,first.(ref))
    pressure = [ideal_eos(st.rho[k],st.T[k],cfg)[1] for k in 1:nz]
    dp = rel(pressure,getindex.(ref,3))
    return (;steps=st.step,drho,dp,mass=abs(sum(st.rho .* dx)-M0)/M0,
            energy=abs(energy_snapshot(st,cfg).E_tot-E0)/E0)
end

function compare_shocks(path,resolutions)
    open(path,"w") do io
        println(io,"zones,sod_steps,rho_L1,p_L1,mass_rel,energy_rel,noh_steps,r_shock,rho_plateau,T_plateau,rho_wall,T_wall")
        for n in resolutions
            s = sod_metrics(n)
            @info "Eulerian Sod" n s
            h = noh_metrics(HydroConfig(gravity=:none),n)
            @info "Spherical Noh" n h
            println(io,join((n,s.steps,s.drho,s.dp,s.mass,s.energy,h.steps,h.rsh/h.rs_exact,
                             h.med_d,h.med_T,h.wall_d,h.wall_T),","))
            flush(io)
        end
    end
end
compare_shocks(ARGS[1],parse.(Int,ARGS[2:end]))
