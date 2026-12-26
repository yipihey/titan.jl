using Test, LinearAlgebra, Titan
using Titan.Config: TitanConfig, MeshConfig, HydroConfig, RadiationConfig, MicrophysicsConfig, ConvectionConfig
using Titan.Residuals: EqLayout, idx_E, idx_F, BoundarySpec, build_old_stage, compute_scales, residual!
using Titan.State: SimState

@testset "Right preconditioning retains the original radiation equations" begin
    NK = Titan.NewtonKrylov
    # Same gas and opacity scales as production gate D4, with a temperature
    # gradient to exercise fluxes and nonuniform energy corrections.
    cfg = TitanConfig(
        mesh=MeshConfig(geometry=:planar, mode=:eulerian, regular_centre=false),
        hydro=HydroConfig(gravity=:none),
        radiation=RadiationConfig(enabled=true, ngroups=1, edges_ev=Float64[]),
        microphysics=MicrophysicsConfig(eos=:ideal, gamma_ideal=5/3, mu_ideal=1.,
            opacity=:constant, kappa_const=0.4, kinetics=:none, include_deuterium=false,
            include_h2_ali=false, include_nucnet=false, include_neutrinos=false),
        convection=ConvectionConfig(enabled=false))
    n = 4
    st = SimState(n,cfg)
    st.r .= range(0.,1.e8;length=n+1)
    st.rho .= 1.e-8
    st.T .= range(2.e4,1.8e4;length=n)
    st.m[2:end] .= cumsum(st.rho .* diff(st.r))
    st.E .= Titan.Constants.A_RAD*1.e16
    bc = BoundarySpec(inner_kind=:wall,outer_kind=:wall,rad_inner=:reflect,rad_outer=:reflect)
    L = EqLayout(cfg)
    dt = inv(Titan.Constants.C_LIGHT * st.rho[1] * cfg.microphysics.kappa_const)
    old = build_old_stage(st,cfg)
    sc = compute_scales(st,cfg;dt)
    args = (st,old,sc,cfg,bc,L,dt,1.)
    nk = NK.NKWorkspace(L.neqn,n+1)
    NK.assemble_band!(nk,args...;precond_only=true)
    @test Titan.BlockSolver.factorize!(nk.penta,nk.E)
    residual!(nk.R0,zeros(nk.n),args...)
    # Use the largest derivative per row as the unit for a controlled
    # nonlocal perturbation to the band. Only the inverse sees this term.
    scales = maximum(reduce((x,y)->max.(x,y),abs.(b) for b in nk.E);dims=2)[:]
    ω = [x > 0 ? inv(x) : 1. for x in scales]
    @test norm(ω .* nk.R0)>0
    cells = idx_E(L,1):L.neqn:n*L.neqn
    D = zeros(2n+1,n)
    for k in 1:n
        D[k,mod1(k+1,n)] = scales[cells[k]]/2
    end
    response = NK.AngularResponse(1,D)
    @test !isnothing(NK._angular_factor(nk,L,response))
    δ = zeros(nk.n)
    baseline = copy(nk.R0)
    result = NK.gmres_solve!(δ,nk,args...,ω;angular_response=response)
    @test result.ok && 0 < result.iters <= cfg.solver.gmres_max_iter
    @test nk.R0 == baseline
    w = similar(δ)
    NK.jv_ad!(w,δ,args...;lresp_mode=3,nk)
    direct = norm(ω .* (w .+ baseline))/norm(ω .* baseline)
    @test direct <= cfg.solver.gmres_tol
    @test direct ≈ result.relres rtol=nk.n*eps()

    # One iteration cannot remove a general nonlocal perturbation. An
    # intentionally unattainable tolerance forces the retry path.
    short = NK.NKWorkspace(L.neqn,n+1;max_gmres=1)
    @test Titan.BlockSolver.factorize!(short.penta,nk.E)
    copyto!(short.R0,baseline)
    ordinary = similar(δ)
    a = NK.gmres_solve!(ordinary,short,args...,ω;rtol_override=eps()^2)
    b = NK.gmres_solve!(δ,short,args...,ω;angular_response=response,rtol_override=eps()^2)
    @test b.iters == 1+a.iters == 2
    @test short.gmres_total == a.iters + b.iters
    @test b.relres == a.relres && δ == ordinary
    # Cross-stage scaling invalidates the angular derivative.
    c = NK.gmres_solve!(δ,short,args...,ω;angular_response=response,
                        precond_scale=ones(nk.n),rtol_override=eps()^2)
    @test c == a && δ == ordinary

    # A failed cross-stage trial must yield to a fresh solve. Exercise the
    # exact boundary and confirm no partial direction escapes on exhaustion.
    full = NK.gmres_solve!(ordinary,nk,args...,ω;rtol_override=eps()^2)
    @test full.iters > 1
    work = nk.gmres_total
    limited = NK.gmres_solve!(δ,nk,args...,ω;rtol_override=eps()^2,reuse_limit=1)
    @test !limited.ok && all(iszero,δ)
    @test nk.gmres_total-work == limited.iters == 1
    retry = NK.gmres_solve!(δ,nk,args...,ω;rtol_override=eps()^2,reuse_limit=full.iters)
    @test retry == full && isequal(δ,ordinary)
    angular = NK.gmres_solve!(δ,nk,args...,ω;angular_response=response,reuse_limit=1)
    @test angular == result
end
