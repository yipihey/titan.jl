# Optional integration test against the verified v1 tables and the independently
# instrumented backward Euler stage. Run with ../popiii_lit as sole argument.
using Test, Titan
using Titan.Trbdf2, Titan.Residuals, Titan.NewtonKrylov, Titan.EnergyLedger
include("../scripts/h2_stage_check.jl")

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
    # The archived compatible.csv used the earlier red interpolation.
    # Repeat its first backward Euler solve from the same initial state
    # as the driver, bypassing stage orchestration and the transfer cache.
    dt = initial.dt_next
    @test st.dt == dt
    @test accepted.h2.endpoint.solves == 1
    ws = H2ALIWorkspace(initial.nz,tables.model)
    field,_ = transfer(initial,cfg,bc,L,dt,tables,ws)
    old = build_old_stage(initial,cfg;h2_field=field)
    reference = copy(initial)
    direct = newton_solve!(reference,old,workspace(),cfg,bc,L,dt,1.0)
    @test direct.converged
    transfer(reference,cfg,bc,L,dt,tables,ws)
    @test st.T[1] ≈ reference.T[1] rtol=cfg.solver.newton_tol
    @test accepted.h2.endpoint.escaped ≈ last(ws.luminosity) rtol=cfg.solver.newton_tol
    # Exercise an already scheduled BE recovery from TR-BDF2 with cold scratch.
    recovery = copy(initial)
    recovery.ctrl.be_fallback_left = 1
    result = advance_step!(recovery,workspace(),controls(base),bc,L;
                           lines=H2Coupling(tables,initial.nz))
    @test result.ok && result.mode == :be
    @test recovery.ctrl.be_fallback_left == 0
    @test recovery.h2_pops == st.h2_pops && result.h2 == accepted.h2
end
