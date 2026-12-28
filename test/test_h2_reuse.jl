# Optional, pass the verified v1 table directory as the sole argument.
using Test, Titan
using Titan.Trbdf2, Titan.Residuals
include("../scripts/h2_inputs.jl")

@testset "Exact H₂ field reuse" begin
    tables = H2Inputs.load(only(ARGS))
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=12,h2_tables=tables)
    lines = H2Coupling(tables,st.nz)
    initialize_h2!(st,cfg,bc,lines)
    sink = Trbdf2._line_snapshot(st,build_old_stage(st,cfg),cfg,bc,EqLayout(cfg),
                                 st.dt_next,1.0,nothing)
    baseline = lines.last
    @testset "Opaque core is opt-in and part of the transfer cache key" begin
        options = Titan.Config.config_to_dict(cfg)
        @test !haskey(options["solver"],"h2_opaque_core")
        options["solver"]["h2_opaque_core"] = true
        trial = Titan.Config.config_from_dict(options)
        @test trial.solver.h2_opaque_core
        @test Titan.Config.config_from_toml(Titan.Config.config_to_toml(trial)) == trial
        mktempdir() do dir
            path = joinpath(dir,"opaque.h5")
            initial = copy(st)
            initialize_h2!(initial,trial,bc,H2Coupling(tables,st.nz))
            Titan.IO.save_checkpoint(path,initial,trial)
            restored,settings = Titan.IO.load_checkpoint(path)
            @test settings == trial
            @test isequal(restored,initial)
        end
        cache = H2Coupling(tables,st.nz)
        for config in (cfg,trial,trial,cfg)
            Trbdf2._transfer!(cache,sink,config,bc)
        end
        @test (cache.transfers,cache.reuses) == (3,1)
        @test cache.ws.pops == st.h2_pops
        options["microphysics"]["h2_tables_sha256"] = ""
        @test_throws ArgumentError Titan.Config.config_from_dict(options)
    end
    @testset "Intermediate population starts and canonical replay" begin
        options = Titan.Config.config_to_dict(cfg)
        @test !haskey(options["solver"],"h2_local_start")
        options["solver"]["h2_local_start"] = true
        trial = Titan.Config.config_from_dict(options)
        @test trial.solver.h2_local_start
        @test Titan.Config.config_from_toml(Titan.Config.config_to_toml(trial)) == trial
        options["solver"]["integrator"] = "be"
        @test_throws ArgumentError Titan.Config.config_from_dict(options)
        warm = H2Coupling(tables,st.nz)
        Trbdf2._transfer!(warm,sink,trial,bc;guess=baseline.field)
        @test isnothing(warm.last)
        # The preliminary populations can differ in the last bits.
        # The public ALI tolerance applies to fractional populations.
        @test maximum(abs,warm.ws.pops-st.h2_pops) <= 1e-12
        restored = Trbdf2._transfer!(warm,sink,trial,bc)
        @test (warm.transfers,warm.reuses) == (2,0)
        @test isequal(warm.ws.pops,st.h2_pops)
        @test isequal(warm.ws.luminosity,lines.ws.luminosity)
        @test Trbdf2._transfer!(warm,sink,trial,bc) === restored
        @test warm.reuses == 1
    end
    @testset "Secant material predictors preserve the formal field" begin
        d = Titan.Config.config_to_dict(cfg)
        @test pop!(d["solver"],"h2_iteration") == "picard"
        @test Titan.Config.config_from_dict(d) == cfg
        d["solver"]["h2_iteration"] = "secant"
        trial = Titan.Config.config_from_dict(d)
        @test trial.solver.h2_iteration == :secant
        @test Titan.Config.config_from_toml(Titan.Config.config_to_toml(trial)) == trial
        d["solver"]["h2_iteration"] = "midpoint_secant"
        trial = Titan.Config.config_from_dict(d)
        @test trial.solver.h2_iteration == :midpoint_secant
        @test Titan.Config.config_from_toml(Titan.Config.config_to_toml(trial)) == trial
        d["solver"]["integrator"] = "be"
        @test_throws ArgumentError Titan.Config.config_from_dict(d)
        d["solver"]["integrator"] = "trbdf2"
        d["solver"]["h2_iteration"] = "unknown"
        @test_throws ArgumentError Titan.Config.config_from_dict(d)
        field(b,j,r,a) = Titan.H2Lines.H2MaterialField(tables,fill(b,1,1),fill(j,1,1),[0.75],[r],[a])
        f = field(0.5,2.,4.,-8.)
        p = field(0.25,3.,2.,2.)
        predict = Trbdf2._line_prediction
        proposal = predict(f,p,1.)
        @test proposal.β == fill(0.75,1,1) && proposal.J == fill(1.,1,1)
        @test proposal.absorbed == [-20.]
        @test f.absorbed == [-8.] && p.absorbed == [2.]
        for a in (0.,NaN,Inf,-3.,3.)
            @test predict(f,p,a) === f
        end
        @test predict(f,field(0.25,3.,2.,Inf),1.) === f
        # The TR field lives at gamma/2. Linear variation from zero
        # recovers the endpoint, including absorption per mass.
        t = Trbdf2.GAMMA/2
        mid = field(0.5+0.25t,2+t,4.,4*(-2+t))
        proposal = Trbdf2._endpoint_prediction(mid,f)
        @test only(proposal.β) ≈ 0.75
        @test only(proposal.J) ≈ 3.
        @test only(proposal.absorbed) ≈ -4.
        @test only(mid.J) == 2+t
        @test isnothing(Trbdf2._endpoint_prediction(f,p)) # extrapolated J < 0
        @test isnothing(Trbdf2._endpoint_prediction(p,f)) # extrapolated β < 0
    end
    @test Trbdf2._transfer!(lines,deepcopy(sink),cfg,bc) === baseline.field
    @test (lines.transfers,lines.reuses) == (1,1)
    @test lines.ws.pops == st.h2_pops

    # The key owns all transport arrays. Even a one-ulp difference matters.
    key = baseline.inputs
    target = deepcopy(key)
    fill!(target.κ,0)
    target.κ[2,:] .= 1
    placed = Trbdf2._line_continuum(target,tables.model.transitions)
    @test size(placed.χ,1) == 231
    @test count(>(0),placed.χ[:,1]) == 50
    for i in 1:12
        x = deepcopy(key)
        (r,u,ρ,T,n,κ,emiss,edges) = x
        a = (r,u,ρ,T,n...,κ,emiss,edges)[i]
        a[2] = nextfloat(a[2])
        @test !isequal(x,key)
    end
    altered = deepcopy(sink)
    altered[:emiss][1,2] *= 2
    changed = Trbdf2._transfer_inputs(altered,cfg,bc)
    @test changed.κ == key.κ
    @test changed.emiss[1,2] == 2key.emiss[1,2] > 0
    # Perturb only the second band. The first band's opacity is unchanged.
    altered[:kap_P][2,2] = nextfloat(altered[:kap_P][2,2])
    altered[:emiss][1,2] = key.emiss[1,2]
    @test !isequal(Trbdf2._transfer_inputs(altered,cfg,bc),key)
    @test !isequal(merge(key,(T_cmb=nextfloat(key.T_cmb),)),key)
    sink[:h2_T][2] = nextfloat(sink[:h2_T][2])
    @test key.T[2] != sink[:h2_T][2]
    Trbdf2._transfer!(lines,sink,cfg,bc)
    @test (lines.transfers,lines.reuses) == (2,1)
    @test lines.last.inputs.T == sink[:h2_T]

    # After an exception, the workspace cannot be presumed intact.
    bad = deepcopy(sink)
    bad[:h2_r][3] = bad[:h2_r][2]
    @test_throws ArgumentError Trbdf2._transfer!(lines,bad,cfg,bc)
    @test isnothing(lines.last)
    Trbdf2._transfer!(lines,sink,cfg,bc)
    @test (lines.transfers,lines.reuses) == (4,1)
    sink[:h2_T][2] = key.T[2]
    Trbdf2._transfer!(lines,sink,cfg,bc)
    @test lines.ws.pops == st.h2_pops
    corrupt = copy(st)
    corrupt.h2_pops[1,1] = nextfloat(corrupt.h2_pops[1,1])
    @test_throws ErrorException Titan.ExplorerFrame.explorer_frame(corrupt,cfg;bc,lines)
    @test (lines.transfers,lines.reuses) == (5,2)

    @testset "h2_precond_reuse config & H2Stage primal-then-tangent memo identity" begin
        d_pr = Titan.Config.config_to_dict(cfg)
        @test !haskey(d_pr["solver"],"h2_precond_reuse")
        d_pr["solver"]["h2_precond_reuse"] = true
        cfg_pr = Titan.Config.config_from_dict(d_pr)
        @test cfg_pr.solver.h2_precond_reuse
        @test Titan.Config.config_from_toml(Titan.Config.config_to_toml(cfg_pr)) == cfg_pr
        d_bad = Titan.Config.config_to_dict(cfg_pr)
        d_bad["microphysics"]["h2_tables_sha256"] = ""
        d_bad["microphysics"]["include_h2_ali"] = false
        @test_throws ArgumentError Titan.Config.config_from_dict(d_bad)

        fld = baseline.field
        stg_cold = Titan.H2Lines.H2Stage(fld, st.nz)
        stg_warm = Titan.H2Lines.H2Stage(fld, st.nz)
        nH, nH2, nHe, nHp, _ = baseline.inputs.n
        ρ1, T1 = baseline.inputs.ρ[1], baseline.inputs.T[1]
        v_prim = Titan.H2Lines.material_cooling!(stg_warm, 1, ρ1, T1, nH[1], nH2[1], nHe[1], nHp[1])
        @test stg_warm.memo[1] !== nothing && !stg_warm.memo[1].has_grad
        Td = Titan.H2Lines.ForwardDiff.Dual(T1, 1.0)
        d_cold = Titan.H2Lines.material_cooling!(stg_cold, 1, ρ1, Td, nH[1], nH2[1], nHe[1], nHp[1])
        d_warm = Titan.H2Lines.material_cooling!(stg_warm, 1, ρ1, Td, nH[1], nH2[1], nHe[1], nHp[1])
        @test stg_warm.memo[1].has_grad
        @test Titan.H2Lines.ForwardDiff.value(d_warm) === v_prim === Titan.H2Lines.ForwardDiff.value(d_cold)
        @test Titan.H2Lines.ForwardDiff.partials(d_warm) === Titan.H2Lines.ForwardDiff.partials(d_cold)
    end
end
