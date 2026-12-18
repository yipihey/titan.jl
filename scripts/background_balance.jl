# Single-state transfer diagnostic. No gas step or nonlinear solve.
using Titan
using Titan.Config, Titan.Residuals
using Titan.Constants: A_RAD, C_LIGHT
using Titan.MeshMotion: zone_volume
using Titan.MultigroupRad: planck_group_fracs!, planck_dB_group_fracs!

function bath_state(n,τ,v,comoving; source_ratio=1.0, energy_ratio=1.0, edges=Float64[],
                    tie_hi=RadiationConfig().flux_tie_hi, transient_ir=false, angular=(;))
    radius = 1e18
    density = 1e-20
    temp = 54.5
    ng = length(edges)+1
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:spherical,mode=:eulerian,regular_centre=true),
        hydro=HydroConfig(gravity=:none),
        radiation=RadiationConfig(;enabled=true,ngroups=ng,edges_ev=edges,t_cmb=temp,
                                  flux_tie_hi=tie_hi,transient_ir=transient_ir,angular...),
        microphysics=MicrophysicsConfig(eos=:ideal,opacity=:constant,
            kappa_const=τ/(density*radius),kinetics=:none,include_deuterium=false,
            include_h2_ali=false,include_nucnet=false,include_neutrinos=false),
        convection=ConvectionConfig(enabled=false))
    bc = BoundarySpec(inner_kind=:wall,outer_kind=:inflow,u_outer=v,
        rho_outer=density,T_outer=temp,rad_inner=:reflect,rad_outer=:cmb,T_rad_outer=temp)
    st = SimState(n,cfg)
    st.r .= range(0,radius,length=n+1)
    st.rho .= density
    st.T .= temp*source_ratio^0.25
    st.u .= v .* (st.r ./ radius)
    for k in 1:n
        st.m[k+1] = st.m[k] + density*zone_volume(st.r[k],st.r[k+1],true)
    end
    # An isotropic lab-frame field has comoving F0 = -(E + P)u
    # through first order in u/c. Keep E unchanged to this order.
    E = A_RAD*temp^4
    b = planck_group_fracs!(zeros(ng),temp,ng,edges)
    st.E .= (E*energy_ratio) .* b
    if comoving
        w = planck_dB_group_fracs!(zeros(ng),temp,ng,edges)
        st.F .= (-(4/3)*E .* w) .* transpose(st.u)
    end
    (;st,cfg,bc,E,radius)
end

function radiation_rows(n,τ,v,comoving; initialize! = identity, kwargs...)
    (;st,cfg,bc,E,radius) = bath_state(n,τ,v,comoving; kwargs...)
    initialize!(st)
    L = EqLayout(cfg)
    δ = zeros(L.neqn*(n+1))
    R = similar(δ)
    dt = radius/C_LIGHT
    old = build_old_stage(st,cfg)
    residual!(R,δ,st,old,compute_scales(st,cfg;dt),cfg,bc,L,dt,1.)
    (;st,R,L,E,radius)
end

function bath_rows(n,τ,v,comoving)
    (;st,R,L,E,radius) = radiation_rows(n,τ,v,comoving)
    energy = sum(R[idx_E(L,1):L.neqn:n*L.neqn])
    # Thin interior rows are in units of area times F/c. The boundary
    # row is in flux units. Normalize by the local first-order boost.
    ratios = [R[(j-1)*L.neqn+idx_F(L,1)]*C_LIGHT /
              (4π*st.r[j]^2 * (-4/3)*st.u[j]*E) for j in 2:n]
    outer = R[n*L.neqn+idx_F(L,1)]/((-4/3)*v*E)
    (;n,τ,v,comoving,energy_erg_s=energy,
      energy_ratio=energy/(4π*radius^2*(4/3)*v*E),
      interior_max=maximum(abs,ratios),outer)
end

function report()
    println("nz,tau,v_cm_s,boosted,energy_erg_s,energy_ratio,interior_max,outer")
    for n in (8,32), τ in (1e-4,1e-8), v in (-1e5,-1e4), boosted in (false,true)
        println(join(values(bath_rows(n,τ,v,boosted)),','))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && report()
