using Test
using Printf
using Titan

@testset "Titan.jl v2 — Phase 0 Gates" begin
    @testset "Constants consistency" begin
        @test isapprox(Titan.Constants.A_RAD, 4 * Titan.Constants.SIGMA_SB / Titan.Constants.C_LIGHT; rtol = 1e-15)
        @test Titan.Constants.M_HE != 4.0 * Titan.Constants.M_H # exact atomic mass, no 0.7% approximation
        @test isapprox(Titan.Constants.D0_H2_EV, 4.478007; atol = 1e-6)
        @test length(Titan.Constants.DEFAULT_MG6_EDGES_EV) == 5
        @test issorted(Titan.Constants.DEFAULT_MG6_EDGES_EV; lt = <)
    end

    @testset "Typed Config & TOML round-trip (zero ENV)" begin
        cfg_default = load_config(joinpath(@__DIR__, "..", "configs", "popiii_default.toml"))
        @test cfg_default.radiation.ngroups == 6
        @test cfg_default.microphysics.eos == :free_energy
        @test cfg_default.microphysics.kinetics == :primordial_coupled
        @test cfg_default.convection.enabled == true
        @test cfg_default.convection.fb_eps == 0.0
        @test n_coupled_species(cfg_default) == 6
        @test n_unknowns_per_zone(cfg_default) == 5 + 12 + 6 + 19 + 1

        toml_str = config_to_toml(cfg_default)
        cfg_rt = config_from_toml(toml_str)
        @test cfg_rt == cfg_default

        # Invalid config caught cleanly
        bad_cfg = TitanConfig(radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = [1.0, 2.0]))
        @test_throws ErrorException validate_config(bad_cfg)
        @test_throws ErrorException config_from_toml("[mesh]\nunknown_key = 1\n")
    end

    @testset "SimState & HDF5 bit-identical checkpoint round-trip" begin
        cfg = TitanConfig()
        nz = 16
        st = SimState(nz, cfg; nnuc = 21, nh2lev = 63)
        st.step = 42
        st.time = 1.234567890123456e9
        st.dt = 3.141592653589793e4
        st.dt_next = 4.0e4
        st.r .= exp.(range(log(1e10), log(1e15); length = nz + 1))
        st.r[1] = 0.0
        st.m .= (0:nz) .* 1e32
        st.u .= -1e5 .* sin.(range(0, π; length = nz + 1))
        st.w .= 1e4 .* collect(0:nz)
        st.rho .= 1e-10 .* (1:nz)
        st.T .= 1e3 .+ 100.0 .* (1:nz)
        st.E .= reshape(collect(Float64, 1:(6 * nz)) .* 1e-3, 6, nz)
        st.F .= reshape(collect(Float64, 1:(6 * (nz + 1))) .* 1e2, 6, nz + 1)
        st.x_chem .= 1e-4
        st.Y_nuc .= 1e-2
        st.h2_pops .= 1e-3
        st.ctrl.dt_prev = 2.5e4
        st.ctrl.err_prev = 0.0123456789
        st.ctrl.be_fallback_left = 1
        st.ctrl.n_accept = 42
        st.ctrl.n_reject_newton = 3
        st.ctrl.n_reject_err = 1

        # In-memory copy/restore bit-identity
        st_copy = copy(st)
        @test isequal(st_copy, st)
        st_copy.T[5] = -999.0
        copyto!(st_copy, st)
        @test isequal(st_copy, st)

        # HDF5 round-trip bit-identity
        mktempdir() do dir
            ckpath = joinpath(dir, "test_ck.h5")
            save_checkpoint(ckpath, st, cfg)
            st2, cfg2 = load_checkpoint(ckpath)
            @test cfg2 == cfg
            @test isequal(st2, st)
        end
    end

    @testset "Zero ENV physics switches in src/" begin
        src_dir = joinpath(@__DIR__, "..", "src")
        for (root, _, files) in walkdir(src_dir), f in files
            endswith(f, ".jl") || continue
            txt = read(joinpath(root, f), String)
            @test !occursin(r"\bENV\s*\[|\b(?:get|get!|haskey|pop!|delete!)\s*\(\s*ENV\b", txt)
        end
    end
end

const ALL_SUITES = [
    "test_rates.jl",
    "test_hminus_pair.jl",
    "test_helmholtz_ions.jl",
    "test_perf_consistency.jl",
    "test_block_subnormal.jl",
    "test_cr_atom.jl",
    "test_cold_capture.jl",
    "test_section3_hygiene.jl",
    "test_cauchy_stagnation.jl",
    "test_section4_5_gates.jl",
    "test_benchmarks_100z.jl",
    "test_phase1.jl",
    "test_gravity_work.jl",
    "test_phase2.jl",
    "test_phase3.jl",
    "test_phase4.jl",
    "test_eos_unified.jl",
    "test_atom_perf_identity.jl",
    "test_production_gates.jl",
    "test_residual_identity.jl",
    "test_av_tensor.jl",
    "test_trbdf2_history.jl",
    "test_atom_second_order.jl",
    "test_stellar_regime.jl",
    "test_vef_lte.jl",
    "test_angular_limits.jl",
    "test_molecular_ir.jl",
    "test_opaque_ir.jl",
    "test_ir_projection.jl",
    "test_transient_ir.jl",
    "test_density_storage.jl",
    "test_central_transport.jl",
    "test_isotope_flux.jl",
    "test_spherical_inflow.jl",
    "test_spherical_transport.jl",
    "test_matched_ir.jl",
    "test_gas_increments.jl",
    "test_density_update.jl",
    "test_boundary_pressure.jl",
    "test_cond_edges.jl",
    "test_lresp_exact_second_order.jl",
    "test_explorer_frame.jl",
    "test_explorer_baryons.jl",
    "test_v2_perf_improvements.jl",
    "test_ifront_closure.jl",
    "test_m1_closure.jl",
    "test_surface_weights.jl",
    "test_column_derivatives.jl",
    "test_science.jl",
    "test_nested_log.jl",
    "test_experiment.jl",
]

const FAST_SUITES = [
    "test_perf_consistency.jl",
    "test_block_subnormal.jl",
    "test_phase1.jl",
    "test_vef_lte.jl",
    "test_cr_atom.jl",
    "test_atom_second_order.jl",
    "test_atom_perf_identity.jl",
    "test_gravity_work.jl",
    "test_residual_identity.jl",
    "test_lresp_exact_second_order.jl",
    "test_m1_closure.jl",
    "test_ifront_closure.jl",
    "test_section3_hygiene.jl",
]

"""
    run_isolated_suite(file::AbstractString; idx::Int = 0, total::Int = 0)

Execute `file` inside a fresh anonymous `Module` (`using Test; using Titan`) within the
current Julia process.  Separate module namespaces prevent top-level
helper/constant collisions and method-redefinition invalidations across suites, so shared
`Titan` and canonical `_MicroTag` AD specializations compile once and stay hot.
"""
function run_isolated_suite(file::AbstractString; idx::Int = 0, total::Int = 0)
    path = isfile(file) ? abspath(file) : joinpath(@__DIR__, basename(file))
    t0 = time()
    tag = replace(basename(path), r"[^A-Za-z0-9_]" => "_")
    mname = gensym(Symbol("TitanTest_", tag))
    mod = @eval Main module $mname
        using Test
        using Titan
    end
    @testset "$(basename(path))" begin
        Base.include(mod, path)
    end
    if total > 0
        @printf("  [%2d/%2d] %-36s (%6.2f s)\n", idx, total, basename(path), time() - t0)
    else
        @printf("  %-36s (%6.2f s)\n", basename(path), time() - t0)
    end
    flush(stdout)
    return nothing
end

const _SELECTED_SUITES = if isempty(ARGS) || ARGS == ["--all"]
    ALL_SUITES
elseif ARGS == ["--fast"]
    FAST_SUITES
else
    collect(ARGS)
end

let t_all = time(), n_s = length(_SELECTED_SUITES)
    @testset "Titan.jl v2 — Combined Module-Isolated Suites ($n_s suites)" begin
        for (i, s) in enumerate(_SELECTED_SUITES)
            run_isolated_suite(s; idx = i, total = n_s)
        end
    end
    @printf("Total combined test wall time (%d suites): %.2f s\n", n_s, time() - t_all)
    flush(stdout)
end
