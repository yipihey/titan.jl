using Test
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.Gravity
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.PrimordialNet

include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))
include(joinpath(@__DIR__, "_nkcheck_av.jl"))

@testset "Phase 4: End-to-End ABN02 Validation & Production Readiness" begin

    # ==========================================================================
    # 1. Static ExternalHalo DM Potential (C¹ Mass, Exact dΦ/dr = G M / r²)
    # ==========================================================================
    @testset "Static ExternalHalo Dark-Matter Potential Exactness" begin
        curves = load_abn02_csv()
        @test haskey(curves, "n_r")
        @test haskey(curves, "M_r")
        @test haskey(curves, "T_M")
        @test haskey(curves, "fH2_M")
        @test haskey(curves, "vr_M")
        @test haskey(curves, "dm_z19_r")

        dm_lr, dm_lρ = curves["dm_z19_r"]
        r_dm_cm    = [10.0^lr * PC_CM for lr in dm_lr]
        rho_dm_cgs = [10.0^lρ * GEV_TO_G for lρ in dm_lρ]
        halo = ExternalHalo(r_dm_cm, rho_dm_cgs)

        # Uniform core inside r_tab[1] (~0.087 pc): M(r) ∝ r³ (zero central point mass!)
        r_core1 = 0.25 * r_dm_cm[1]
        r_core2 = 0.50 * r_dm_cm[1]
        @test halo_mass(halo, 0.0) == 0.0
        @test isapprox(halo_mass(halo, r_core2) / halo_mass(halo, r_core1), 8.0; rtol = 1e-14)

        # Exact derivative dΦ_DM / dr === G M_DM(r) / r² across core, halo interior, and outer tail
        for r_test in (0.3 * r_dm_cm[1], 1.5 * r_dm_cm[1], 10.0 * r_dm_cm[1], 1.5 * r_dm_cm[end])
            dphi_ad = ForwardDiff.derivative(r -> halo_potential(halo, r), r_test)
            g_exact = G_NEWTON * halo_mass(halo, r_test) / (r_test^2)
            @test isapprox(dphi_ad, g_exact; rtol = 1e-12)
        end

        # ForwardDiff exactness of halo_mass(h, r): dM/dr == 4π r² ρ_DM(r)
        r_mid = sqrt(r_dm_cm[5] * r_dm_cm[6])
        dM_ad = ForwardDiff.derivative(r -> halo_mass(halo, r), r_mid)
        rho_mid = rho_dm_cgs[5] * (r_mid / r_dm_cm[5])^halo.alpha[5]
        @test isapprox(dM_ad, 4.0 * π * r_mid^2 * rho_mid; rtol = 1e-12)
    end

    # ==========================================================================
    # 2. Hard CI Gates 1-3 on Full ABN02 Profile (configs/popiii_default.toml)
    # ==========================================================================
    @testset "HARD CI GATES 1-3 on ABN02 6-Group Primordial Halo" begin
        # Full 43-unknown/zone ABN02 state (TDC + 19-iso NucNet + Neutrinos + 6 groups + 6 species + DM halo)
        prob_full = build_abn02_state(; nz = 16, include_dm = true,
                                      include_convection = true,
                                      include_nucnet = true,
                                      include_neutrinos = true,
                                      mesh_mode = :lagrangian)
        L_full = EqLayout(prob_full.cfg)
        @test L_full.neqn == 43
        prob_full.st.w[2:16] .= 1.0e3
        old_full = build_old_stage(prob_full.st, prob_full.cfg)

        # Gate 1: nkcheck < 1e-6 on ALL 24 equations with ExternalHalo DM gravity & TDC at ρ < 1e-20!
        # The u rows at the exact homologous collapse state sit on the C0 kink of the tensor AV (dudr ~ 0 with round-off sign):
        # exact treatment shared with test_production_gates D1(i) (invariant-set plain FD / frozen-indicator J.v), same 1e-6 on every row.
        r_full = nkcheck_av_sets(prob_full.st, prob_full.cfg, prob_full.bc, 1.0e7, 1.0)
        chk_full = r_full.chk
        @info "phase4 gate 1: u rows set A = $(length(r_full.setA)) (worst $(maximum(r_full.eA, init = 0.0))), set B = $(length(r_full.setB)) (worst $(maximum(r_full.eB, init = 0.0))), edge u rows $(r_full.edge), worst non-u $(r_full.worst_nonu)"
        @test r_full.worst_nonu < 1e-6
        @test all(e < 1e-6 for e in r_full.eA)
        @test all(e < 1e-6 for e in r_full.eB)
        @test all(e < 1e-6 for e in r_full.edge)

        # Gate 2: Exact ETOTMON (including static DM halo potential energy!) on ABN02 6-group step
        prob_c = build_abn02_state(; nz = 20, include_dm = true,
                                   include_convection = false,
                                   integrator = :be, dt_init = 2.0e6, newton_tol = 1e-8)
        L_c  = EqLayout(prob_c.cfg)
        nk_c = NKWorkspace(L_c.neqn, prob_c.st.nz + 1; max_gmres = 40)
        max_imb = 0.0
        for _ in 1:3
            st_prev = copy(prob_c.st)
            res = advance_step!(prob_c.st, nk_c, prob_c.cfg, prob_c.bc, L_c)
            @test res.ok
            rep = check_step_energy(st_prev, prob_c.st, prob_c.cfg, prob_c.bc, res.dt_used, 1.0)
            max_imb = max(max_imb, rep.rel_imbalance)
        end
        @test max_imb < 1e-8

        # Gate 3: Mid-run HDF5 Restart Bit-Identity on ABN02 6-group collapse
        tmp = tempname() * ".h5"
        save_checkpoint(tmp, prob_c.st, prob_c.cfg)
        st2, cfg2 = load_checkpoint(tmp)
        rm(tmp; force = true)
        @test isequal(prob_c.st, st2)
        @test cfg2 == prob_c.cfg
        for _ in 1:3
            r1 = advance_step!(prob_c.st, nk_c, prob_c.cfg, prob_c.bc, L_c)
            r2 = advance_step!(st2,       nk_c, cfg2,       prob_c.bc, L_c)
            @test r1.ok && r2.ok
        end
        @test isequal(prob_c.st, st2)
    end

    # ==========================================================================
    # 3. Early-Epoch ABN02 6-Group Collapse Smoke Test & Mesh Convergence (nz=24 vs 36, 31.7 kyr)
    # ==========================================================================
    @testset "ABN02 6-Group Primordial Collapse Smoke Test & Mesh Convergence (nz=24 vs 36, 31.7 kyr)" begin
        t_end = 1.0e12 # ~31.7 kyr (~0.65 central free-fall time)
        r24 = run_abn02_collapse(; nz = 24, t_target = t_end, max_steps = 80, verbose = false)
        r36 = run_abn02_collapse(; nz = 36, t_target = t_end, max_steps = 80, verbose = false)

        for r in (r24, r36)
            @test r.n_ok >= 20
            @test isapprox(r.st.time, t_end; rtol = 1e-6)
            @test r.rho_ratio > 1.25                      # core collapse well underway
            @test 255.0 < r.st.T[1] < 360.0               # H₂-cooled collapse matching ABN02
            @test r.st.x_chem[I_H2, 1] > 1.92e-3          # net H₂ formation during collapse
            L_ir = 4.0 * π * r.st.r[end]^2 * r.st.F[1, end]
            @test L_ir > 1.0e37                           # outward H₂ IR cooling luminosity
        end

        # Quantitative mesh-resolution convergence between nz = 24 and nz = 36 at identical t = 31.7 kyr
        @test isapprox(r24.st.rho[1], r36.st.rho[1]; rtol = 0.10)
        @test isapprox(r24.st.T[1],   r36.st.T[1];   rtol = 0.05)
        @test isapprox(r24.st.x_chem[I_H2, 1], r36.st.x_chem[I_H2, 1]; rtol = 0.05)
    end

    # ==========================================================================
    # 4. Production Hygiene Gate: Zero Legacy Globals / Threads.threadid() in src/
    # ==========================================================================
    @testset "Production Hygiene: Zero threadid() Pools or Legacy Globals in src/" begin
        src_dir = joinpath(@__DIR__, "..", "src")
        for (root, _, files) in walkdir(src_dir), f in files
            endswith(f, ".jl") || continue
            raw = read(joinpath(root, f), String)
            # Strip triple-quoted docstrings and line comments so we inspect executable code only
            code = replace(raw, r"\"\"\"[\s\S]*?\"\"\"" => "")
            code = replace(code, r"#[^\n]*" => "")
            @test !occursin("Threads.threadid()", code)
            @test !occursin("JSTATE", code)
            @test !occursin("ZONE[]", code)
            @test !occursin("NLOIT", code)
        end
    end

end
