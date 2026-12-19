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
    @testset "Held gas energy before radiation refresh" begin
        # Synthetic powers in erg/s. At dt=2 s and energy 8 erg the
        # allowed power is four times the dimensionless tolerance.
        rows = zeros(2L.neqn)
        tol = cfg.solver.newton_tol
        closed(combined; m=2.,cs=2.) = Trbdf2._held_gas_closed(
            rows,[false,combined],[2.,m],[2.,cs],L,2.,tol)
        rows[L.neqn+L.it] = 4tol
        @test closed(false)
        rows[L.neqn+L.it] = nextfloat(4tol)
        @test !closed(false)
        @test closed(false; m=3.)
        @test closed(false; cs=3.)
        rows[L.neqn+idx_E(L,1)] = rows[L.neqn+L.it]
        @test closed(true)
        rows[L.neqn+L.it] = 0
        @test !closed(true)
        @test closed(false)
        @test !closed(false; cs=Inf)
        @test !closed(false; m=0.)
        rows[L.it] = NaN
        @test !closed(false)
    end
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
    # Repeat the first held-field BE solve from h2_stage_check.jl directly.
    # material/compatible.csv used an earlier ABN02 initial profile. Build
    # both solutions from the same cloud and bypass advance_step! for this
    # reference. At this short interval a single field refresh must suffice.
    @test st.dt == initial.dt_next == 2e6
    reference = copy(initial)
    fresh = H2Coupling(tables,initial.nz)
    initialize_h2!(reference,cfg,bc,fresh)
    old = build_old_stage(reference,cfg;h2_field=fresh.last.field)
    direct = newton_solve!(reference,old,workspace(),cfg,bc,L,st.dt,1.0)
    @test direct.converged
    sink = Trbdf2._line_snapshot(reference,old,cfg,bc,L,st.dt,1.0,nothing)
    Trbdf2._transfer!(fresh,sink,cfg,bc)
    escaped = last(fresh.ws.luminosity)
    @test accepted.h2.endpoint.solves == 1
    @test all(isapprox.(st.T,reference.T;rtol=cfg.solver.newton_tol))
    @test accepted.h2.endpoint.escaped ≈ escaped rtol=cfg.solver.newton_tol
    # Exercise an already scheduled BE recovery from TR-BDF2 with cold scratch.
    recovery = copy(initial)
    recovery.ctrl.be_fallback_left = 1
    result = advance_step!(recovery,workspace(),controls(base),bc,L;
                           lines=H2Coupling(tables,initial.nz))
    @test result.ok && result.mode == :be
    @test recovery.ctrl.be_fallback_left == 0
    @test recovery.h2_pops == st.h2_pops && result.h2 == accepted.h2
    @testset "No endpoint extrapolation on a single TR solve or BE recovery" begin
        function first_step(method, fallback)
            gas = copy(initial)
            gas.ctrl.be_fallback_left = fallback
            fresh = H2Coupling(tables,gas.nz)
            next = advance_step!(gas,workspace(),controls(base;h2_iteration=method),bc,L;lines=fresh)
            @test next.ok && next.mode == (fallback == 0 ? :trbdf2 : :be)
            if fallback == 0
                @test next.h2.midpoint.solves == 1
            else
                @test next.h2.midpoint === nothing
            end
            @test fresh.predictions == 0
            (gas,next.h2,fresh.transfers)
        end
        for fallback in (0,1)
            @test isequal(first_step("midpoint_secant",fallback),first_step("secant",fallback))
        end
    end
end
