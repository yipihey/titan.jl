using Test, Titan, ForwardDiff
using Titan.Config: TitanConfig, SolverConfig, MeshConfig, HydroConfig, RadiationConfig,
                    MicrophysicsConfig, ConvectionConfig, config_to_dict, config_from_dict,
                    validate_config
using Titan.Residuals: EqLayout, idx_E, idx_F, BoundarySpec, build_old_stage, compute_scales, residual!
using Titan.State: SimState

@testset "LW angular response agrees with the full directional derivative" begin
    NK = Titan.NewtonKrylov
    cfg = TitanConfig(mesh=MeshConfig(geometry=:spherical, mode=:eulerian, regular_centre=true),
        hydro=HydroConfig(gravity=:none), solver=SolverConfig(precond_lw=true),
        radiation=RadiationConfig(enabled=true, t_cmb=8000.),
        microphysics=MicrophysicsConfig(eos=:ideal, gamma_ideal=5/3, mu_ideal=1.,
            opacity=:constant, kappa_const=0.4, kappa_scat_frac=0.7, kinetics=:none,
            include_deuterium=false, include_h2_ali=false, include_nucnet=false,
            include_neutrinos=false), convection=ConvectionConfig(enabled=false))
    @test !haskey(config_to_dict(TitanConfig())["solver"],"precond_lw")
    @test validate_config(config_from_dict(config_to_dict(cfg)))==cfg
    bad=config_to_dict(cfg)
    bad["solver"]["use_krylov"]=false
    @test_throws ArgumentError validate_config(config_from_dict(bad))
    n=6
    L=EqLayout(cfg)
    st=SimState(n,cfg)
    st.r .= range(0.,1.5e8;length=n+1)
    st.rho .= 1.e-8 .* (2.0 .^ (0:n-1))
    st.T .= range(2.e4,1.8e4;length=n)
    st.m[2:end] .= cumsum(st.rho .* ((4π/3).*diff(st.r.^3)))
    st.E .= Titan.Constants.A_RAD*1.e16
    st.u .= range(0.,1.e5;length=n+1)
    bc=BoundarySpec(inner_kind=:wall,outer_kind=:wall,rad_inner=:reflect,rad_outer=:cmb)
    old=build_old_stage(st,cfg)
    dt=inv(Titan.Constants.C_LIGHT*st.rho[1]*cfg.microphysics.kappa_const)
    sc=compute_scales(st,cfg;dt)
    nk=NK.NKWorkspace(L.neqn,n+1)
    cells=idx_E(L,3):L.neqn:n*L.neqn
    faces=idx_F(L,3):L.neqn:nk.n
    rows=vcat(cells,faces)
    d=zeros(nk.n)
    d[cells]=cos.(1:n)
    D=NK._NKJvDual
    v=[D(0.,ForwardDiff.Partials((x,))) for x in d]
    for theta in (0.5,1.)
        args=(st,old,sc,cfg,bc,L,dt,theta)
        J=NK._lw_response(nk,args...,nothing).derivative
        @test maximum(abs,J)>0
        # Compare every row, including near-cancellation. Scale floating
        # point noise by the two actions and absolute angular contributions.
        full=similar(d)
        NK.jv_ad!(full,d,args...;lresp_mode=3)
        frozen=similar(v)
        residual!(frozen,v,args...;freeze_nonlocal=true,lresp_mode=3)
        a=full[rows]
        b=ForwardDiff.partials.(frozen[rows],1)
        scale=abs.(a)+abs.(b)+abs.(J)*abs.(d[cells])
        @test all(abs.(a.-b.-J*d[cells]).<=128eps().*scale)
    end
end
