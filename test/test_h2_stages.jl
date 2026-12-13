# Optional integration test against the verified v1 tables and the independently
# instrumented backward Euler stage. Run with ../popiii_lit as sole argument.
using Test, Titan
using Titan.Trbdf2, Titan.Residuals, Titan.NewtonKrylov, Titan.EnergyLedger
include("../scripts/h2_inputs.jl")

function controls(cfg;kwargs...)
    d = Titan.Config.config_to_dict(cfg)
    d["hydro"]["compatible_gravity_work"] = true
    for (k,v) in kwargs
        d["solver"][string(k)] = v
    end
    Titan.Config.config_from_dict(d)
end

@testset "Implicit H₂ retry and backward Euler" begin
    tables = H2Inputs.load(only(ARGS))
    initial,base,bc = Titan.ABN02.production(:eulerian;nz=12,h2_tables=tables)
    lines = H2Coupling(tables,initial.nz)
    cfg = controls(base;integrator="be")
    initialize_h2!(initial,cfg,bc,lines)
    L = EqLayout(cfg)
    workspace() = NKWorkspace(L.neqn,initial.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    st = copy(initial)
    @test_throws ArgumentError advance_step!(st,workspace(),cfg,bc,L)
    @test_throws ArgumentError advance_step!(st,workspace(),controls(cfg;theta_be=0.5),bc,L;lines)
    @test isequal(st,initial)
    # Make the single allowed attempt fail. Only the rejection counter
    # may change, even though the trial scratch contains fresh populations.
    fail = controls(cfg;newton_max_iter=1,max_retries=1)
    rejected = advance_step!(st,workspace(),fail,bc,L;lines)
    @test !rejected.ok && rejected.mode == :max_retries
    expected = copy(initial)
    expected.ctrl.n_reject_newton += 1
    @test isequal(st,expected)
    accepted = advance_step!(st,workspace(),cfg,bc,L;lines)
    @test accepted.ok && accepted.mode == :be
    @test accepted.h2.midpoint === nothing
    @test accepted.h2.escaped_erg == st.dt*last(lines.ws.luminosity)
    @test accepted.h2.held_erg == st.dt*accepted.h2.endpoint.held
    @test st.h2_pops == lines.ws.pops && st.h2_pops != initial.h2_pops
    @test_throws ArgumentError check_step_energy(initial,st,cfg,bc,st.dt,1.0)
    report = check_step_energy(initial,st,cfg,bc,st.dt,1.0;h2=accepted.h2)
    @test isfinite(report.imbalance)
    @test_throws ArgumentError check_trbdf2_energy(initial,initial,st,cfg,bc,st.dt;h2=accepted.h2)
    rebuilt = Titan.EnergyLedger._radiation_pressure_work(initial,st,cfg,bc,st.dt,1.,nothing,nothing)
    @test rebuilt == accepted.h2.endpoint.rad_pressure_erg_s
    file = joinpath(@__DIR__,"..","docs","verification","h2","material","compatible.csv")
    rows = readlines(file)
    ref = Dict(zip(split(first(rows),','),split(first(filter(s->startswith(s,"true,true,1,"),rows)),',')))
    @test st.dt == parse(Float64,ref["dt"])
    # Cross-check solved quantities to the requested Newton accuracy.
    @test st.T[1] ≈ parse(Float64,ref["Tc"]) rtol=cfg.solver.newton_tol
    @test accepted.h2.endpoint.escaped ≈ parse(Float64,ref["escaped"]) rtol=cfg.solver.newton_tol
    # Exercise an already scheduled BE recovery from TR-BDF2 with cold scratch.
    recovery = copy(initial)
    recovery.ctrl.be_fallback_left = 1
    result = advance_step!(recovery,workspace(),controls(base),bc,L;
                           lines=H2Coupling(tables,initial.nz))
    @test result.ok && result.mode == :be
    @test recovery.ctrl.be_fallback_left == 0
    @test recovery.h2_pops == st.h2_pops && result.h2 == accepted.h2
end
