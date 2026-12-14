module TransientIR
using Test, ForwardDiff
include("../scripts/background_balance.jl")
import Titan.TimeRays as Rays
using Titan.Trbdf2: GAMMA, B_BDF, C2

# Unit sphere with emission switched on, c = 1. Before t = 1 the
# centre is shielded from boundary changes by light travel time.
function turnon_tr(n,steps)
    geo = Rays.geometry(collect(0:n)./n)
    grid = geo.disk
    dt = 0.25/steps
    χ = ones(n)
    h = zeros(length(grid.length),4)
    g,s = similar(h),similar(h)
    trial = similar(h)
    out = Rays.field(grid,trial)
    defect = 0.
    for _ in 1:steps
        stage = Rays.Stage(geo,h,false)
        Rays.advance!(out,Rays.field(grid,h),grid,χ,χ,GAMMA*dt/2,0.)
        rate = 1 .- out.energy .- diff(out.power_c)./grid.volume
        Rays.endpoint!(g,stage,trial,0.5)
        Rays.extrapolate!(s,h,g,B_BDF)
        Rays.advance!(out,Rays.field(grid,s),grid,χ,χ,C2*dt,0.)
        rate2 = 1 .- out.energy .- diff(out.power_c)./grid.volume
        expected = dt .* ((1-C2).*rate .+ C2.*rate2)
        delta = out.energy .- Rays.moments!(Rays.field(grid,h),grid)
        defect = max(defect,maximum(abs,delta .- expected))
        Rays.endpoint!(h,Rays.Stage(geo,s,false),trial,1.)
    end
    abs(out.energy[1]+expm1(-0.25)),defect
end

@testset "Time-dependent angular history" begin
    results = [turnon_tr(64,m) for m in (4,8,16)]
    @info "Central error and maximum shell defect" results
    # For second order, halving dt reduces temporal error by four.
    # Check at least order 1.8 over these two refinements.
    @test all(first.(results[1:2]) .> 2^1.8 .* first.(results[2:3]))
    @test maximum(last,results) < 64eps() # shell balance in units of the bath
    grid = Rays.disk(collect(0.:6.))
    h = zeros(length(grid.length),4)
    function response(x)
        out = Rays.field(grid,similar(h,typeof(x)))
        Rays.advance!(out,Rays.field(grid,h),grid,ones(6),fill(x,6),1.,0.)
        out.power_c[2]
    end
    @test ForwardDiff.derivative(response,1.) ≈ response(1.)
    @test iszero(h)
end

@testset "Coupled stages and checkpoint continuation" begin
    n = 8
    (;st,cfg,bc,E,radius) = bath_state(n,0.1,-1e4,true;source_ratio=2.,transient_ir=true)
    L = EqLayout(cfg)
    work() = NKWorkspace(L.neqn,n+1)
    step!(state,nk) = advance_step!(state,nk,cfg,bc,L)
    nk = work()
    st.dt_next = radius/C_LIGHT/20
    # A physical midpoint deficit may extrapolate below zero. This
    # makes the stage unacceptable, leaving its saved input untouched.
    old = build_old_stage(st,cfg)
    h = zero(st.ir_history)
    h[:,1] .= -0.75*E
    sink = Dict(:ir_bath=>E,:ir_trial=>h)
    @test !Titan.Trbdf2._accept_ir!(copy(st),old,sink,0.5)
    @test Titan.Trbdf2._accept_ir!(copy(st),old,sink,1.)
    # A nonpositive required shell mean must not fall through to
    # accepting the unmodified (otherwise admissible) raw history.
    invalid = Dict{Symbol,Any}(:ir_bath=>E,:ir_trial=>h,:ir_shift=>nothing)
    @test !Titan.Trbdf2._accept_ir!(st,old,invalid,1.)
    @test iszero(old.ir.old) && iszero(st.ir_history)
    broken = copy(st)
    broken.E[1,1] *= 2
    @test_throws ArgumentError step!(broken,nk)
    @test step!(st,nk).ok
    @test st.step == 1
    @test !iszero(st.ir_history)
    grid = Rays.disk(st.r)
    function discrepancy(state)
        angular = Rays.moments!(Rays.field(grid,state.ir_history),grid)
        maximum(abs, state.E[1,:] .- E .- angular)/E
    end
    @info "First step" discrepancy(st) st.dt
    @test discrepancy(st) < cfg.solver.newton_tol
    mktempdir() do dir
        path = joinpath(dir,"cloud.h5")
        save_checkpoint(path,st,cfg)
        restored,cfg2 = load_checkpoint(path)
        @test cfg2 == cfg
        @test isequal(st,restored)
        @test step!(st,nk).ok
        @test step!(restored,work()).ok
        @test isequal(st,restored)
        @test discrepancy(st) < cfg.solver.newton_tol
    end
end
end
