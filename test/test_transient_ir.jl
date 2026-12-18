module TransientIR
using Test, ForwardDiff, HDF5
include("../scripts/background_balance.jl")
import Titan.TimeRays as Rays
using Titan.Trbdf2: GAMMA, B_BDF, C2

@testset "Positive TR endpoint feasibility" begin
    (;st,cfg) = bath_state(4,0.1,0.,true;edges=[0.01,0.02,0.03],transient_ir=true)
    L = EqLayout(cfg)
    st.r .= 0:4
    st.E .= 1
    dt = 2.
    rows = zeros(L.neqn*(st.nz+1))
    dm = fill(2.,st.nz)
    cs = fill(3.,st.nz)
    kap = fill(4/C_LIGHT,size(st.E))
    measure() = Titan.Trbdf2._midpoint_defect(st,L,dt,rows,dm,cs,kap)
    row(k,g) = (k-1)*L.neqn + idx_E(L,g)
    rows[row(1,1)] = 1000. # separate angular equation
    rows[row(1,2)] = 1. # positive but removable by reducing E
    @test measure().fraction == 0
    # At E=0, two groups overshoot the available power by 6 and 3.
    # The deficit in another group cannot compensate either excess.
    storage = zone_volume(1.,2.,true)/dt
    rows[row(2,2)] = storage + 4 + 6
    rows[row(2,3)] = storage + 4 + 3
    rows[row(2,4)] = -100
    rows[row(1,2)] = zone_volume(0.,1.,true)/dt + 4 + 8
    peak = measure()
    @test (peak.shell,peak.group) == (2,2)
    @test peak.erg ≈ dt*(1+B_BDF)*9
    @test peak.acoustic == 18
    @test peak.fraction ≈ (1+B_BDF)
    rows[row(3,2)] = NaN
    @test measure().fraction == Inf
end

@testset "IR changes below one energy spacing" begin
    (;st,cfg,bc,E,radius) = bath_state(8,0.1,0.,true;transient_ir=true)
    L = EqLayout(cfg)
    dt = radius/C_LIGHT
    sc = compute_scales(st,cfg;dt)
    old = build_old_stage(st,cfg)
    d = zeros(L.neqn*(st.nz+1))
    k = 3
    idx = (k-1)*L.neqn+idx_E(L,1)
    W = Titan.Residuals._ir_storage
    V = old.dV[k]
    # Two observed TR proposals, smaller BDF proposals and decreases.
    for width in (0.55098467,0.79173897,0.27549,0.39587,-0.25,-0.8,1/64)
        s = copy(st)
        raw = width*eps(E)/E
        d[idx] = Titan.NewtonKrylov._radiation_step(raw,1,s)
        apply_update!(s,d,sc,L)
        change = (s.E[1,k]-E)+s.ir_lo[k]
        @test change ≈ width*eps(E) rtol=4eps()
        @test s.E[1,k]+s.ir_lo[k] == s.E[1,k]
        @test W(s.E[1,k],s.ir_lo[k],V,old,k) ≈ change*V rtol=eps()
        R = similar(d)
        residual!(R,d,st,old,sc,cfg,bc,L,dt,1.)
        trial = similar(d)
        residual!(trial,zero(d),s,old,sc,cfg,bc,L,dt,1.)
        @test R[idx] == trial[idx]
        combined = Titan.Trbdf2.combine_bdf2_old(st,s,cfg;bc,old_n=old)
        @test (combined.E[1,k]-E)+combined.ir.energy_lo[k] ≈ (1+B_BDF)*change rtol=4eps()
    end
    function storage(x)
        hi,lo = Titan.Residuals._ir_update(E,0.,x)
        W(hi,lo,V,old,k)
    end
    @test ForwardDiff.derivative(storage,0.) ≈ V*E rtol=2eps()
    @test ForwardDiff.derivative(x->W(E,0.,x,old,k),V) == E
    # Accumulate tiny increments, then compare the ledger against an
    # independent volume-weighted sum at high precision.
    s = copy(st)
    d[idx] = eps(E)/(64E)
    for _ in 1:80
        apply_update!(s,d,sc,L)
    end
    @test s.E[1,k]==nextfloat(E)
    @test s.ir_lo[k]/eps(E) ≈ 0.25 rtol=64eps()
    delta = (BigFloat(s.E[1,k])+s.ir_lo[k]-E)*V
    rad(a) = Titan.EnergyLedger._energy_components(a,cfg,nothing).E_rad
    @test Float64(rad(s)-rad(st)) ≈ Float64(delta) rtol=eps()*sum(old.dV)/V
    @test !isequal(s,st)
    copyto!(s,st)
    @test isequal(s,st)
    @test iszero(s.ir_lo)
    @test isempty(SimState(8,bath_state(8,.1,0.,true).cfg).ir_lo)
end

@testset "Compensated continuum groups" begin
    (;st,cfg,bc,radius) = bath_state(5,0.1,0.,true;edges=[0.01,0.02],transient_ir=true)
    settings = Titan.Config.config_to_dict(cfg)
    @test !haskey(settings["radiation"],"compensated_exchange")
    settings["radiation"]["compensated_exchange"] = true
    wide = Titan.Config.config_from_dict(settings)
    @test wide != cfg
    @test config_from_toml(config_to_toml(wide)) == wide
    @test_throws DimensionMismatch Titan.State.check_ir_storage(st,wide)
    settings["radiation"]["transient_ir"] = false
    @test_throws ArgumentError validate_config(Titan.Config.config_from_dict(settings))
    st.E_lo = zeros(size(st.E))
    L = EqLayout(wide)
    dt = radius/C_LIGHT
    sc = compute_scales(st,wide;dt)
    old = build_old_stage(st,wide)
    s = copy(st)
    k = 2
    d = zeros(L.neqn*(st.nz+1))
    for g in 1:3
        e = st.E[g,k]
        @test e > 0
        d[(k-1)*L.neqn+idx_E(L,g)] = eps(e)/(4e)
    end
    apply_update!(s,d,sc,L)
    @test s.E==st.E && !isequal(s,st)
    @test iszero(st.E_lo)
    hist = Titan.Trbdf2.combine_bdf2_old(st,s,wide;bc)
    for g in 1:3
        lo = s.E_lo[g,k]
        @test lo ≈ eps(st.E[g,k])/4 rtol=4eps()
        @test Titan.Residuals._ir_storage(s.E[g,k],lo,old.dV[k],old,k,g) == lo*old.dV[k]
        gap = (hist.E[g,k]-st.E[g,k])+hist.ir.energy_lo[g,k]
        @test gap ≈ (1+B_BDF)*lo rtol=4eps()
    end
    rad(a) = Titan.EnergyLedger._energy_components(a,wide,nothing).E_rad
    @test Float64(rad(s)-rad(st)) ≈ sum(s.E_lo[:,k])*old.dV[k] rtol=8eps()*sum(old.dV)/old.dV[k]
    mktempdir() do dir
        file=joinpath(dir,"compensated.h5")
        save_checkpoint(file,s,wide)
        restored,c = load_checkpoint(file)
        @test c==wide && isequal(restored,s)
        h5open(file,"r+") do f
            delete_object(f["state"],"E_lo")
        end
        @test_throws ErrorException load_checkpoint(file)
        s.E_lo[3,k] = eps(s.E[3,k])
        @test_throws ErrorException save_checkpoint(file,s,wide)
    end
end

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
        stage = Rays.Stage(geo,h,false,zeros(n))
        Rays.advance!(out,Rays.field(grid,h),grid,χ,χ,GAMMA*dt/2,0.)
        rate = 1 .- out.energy .- diff(out.power_c)./grid.volume
        Rays.endpoint!(g,stage,trial,0.5)
        Rays.extrapolate!(s,h,g,B_BDF)
        Rays.advance!(out,Rays.field(grid,s),grid,χ,χ,C2*dt,0.)
        rate2 = 1 .- out.energy .- diff(out.power_c)./grid.volume
        expected = dt .* ((1-C2).*rate .+ C2.*rate2)
        delta = out.energy .- Rays.moments!(Rays.field(grid,h),grid)
        defect = max(defect,maximum(abs,delta .- expected))
        Rays.endpoint!(h,Rays.Stage(geo,s,false,zeros(n)),trial,1.)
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

# Exercise both contiguous and compressed angular histories.
@testset "Coupled stages and checkpoint continuation ($n shells)" for n in (8,32)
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
        maximum(abs, state.E[1,:] .- E .+ state.ir_lo .- angular)/E
    end
    @info "First step" discrepancy(st) st.dt
    @test discrepancy(st) < cfg.solver.newton_tol
    mktempdir() do dir
        path = joinpath(dir,"cloud.h5")
        save_checkpoint(path,st,cfg)
        h5open(path) do f
            @test HDF5.ischunked(f["state/ir_history"]) == (n == 32)
        end
        restored,cfg2 = load_checkpoint(path)
        @test !iszero(st.ir_lo)
        @test restored.ir_lo == st.ir_lo
        @test cfg2 == cfg
        @test isequal(st,restored)
        @test step!(st,nk).ok
        @test step!(restored,work()).ok
        @test isequal(st,restored)
        @test discrepancy(st) < cfg.solver.newton_tol
        h5open(path,"r+") do f
            delete_object(f["state"],"ir_lo")
        end
        @test_throws ErrorException load_checkpoint(path)
        h5open(path,"r+") do f
            attrs(f)["format_version"] = "titan-v2.1"
        end
        legacy,_ = load_checkpoint(path)
        @test iszero(legacy.ir_lo)
        legacy.ir_lo[1] = eps(legacy.E[1,1])
        @test_throws ErrorException save_checkpoint(path,legacy,cfg)
    end
end
end
