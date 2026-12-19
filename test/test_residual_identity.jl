# Exactness gates for the linear-response / EOS dedupe in `residual!` (v2-prod-lresp).
# Standalone:  julia -t 4 --project=. test/test_residual_identity.jl
using Test
using LinearAlgebra
using ForwardDiff
using ForwardDiff: Dual, value, partials
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.LinearResponse
include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

@testset "Residual identity: one atom solve per zone, memoized base pass, exact values" begin
    nz = 16

    for (label, hot, θ, dt) in (("IC", false, 1.0, 2.0e6), ("hot convective", true, 1.0, 2.0e6),
                                ("hot convective θ=0.5", true, 0.5, 1.0e5))
        @testset "$label" begin
            prob = build_abn02_state(; nz, include_dm = true, include_convection = true,
                                     include_nucnet = true, include_neutrinos = true, mesh_mode = :lagrangian)
            st, cfg, bc = prob.st, prob.cfg, prob.bc
            old = build_old_stage(st, cfg)       # old stage = the IC
            st.w[2:nz] .= 1.0e3
            # AV (proto AVTENSION = 0) has a C0 kink at dudr = 0: the flat infall core is nearly homologous (dudr ~ 0) and at the
            # regular centre dudr_1 = -u_1/r_2 = 0 at u_1 = 0.  nkcheck only evaluates the residual: put the state on the smooth
            # side (deterministic 1e-3 relative jitter of u, u_1 > 0).
            for j in 2:nz; st.u[j] *= 1 + 1e-3 * sin(0.41j + 0.3); end
            st.u[1] = 0.1 * maximum(abs, st.u)
            if hot
                for k in 1:(nz ÷ 2); st.T[k] *= 3.0; end
            end
            L = EqLayout(cfg)
            sc = Residuals.compute_scales(st, cfg)
            n = L.neqn * (nz + 1)
            δ0 = zeros(n)
            pre = Residuals.precomp_nuc_eos(st, old, cfg, θ)
            @test pre isa LinearResponse.LRespCache

            # (i) Float64 residual === value part of the Dual residual (zero seeded partial)
            R = zeros(n)
            Residuals.residual!(R, δ0, st, old, sc, cfg, bc, L, dt, θ)
            D = Dual{ForwardDiff.Tag{Nothing,Float64},Float64,1}
            δd = [D(0.0, ForwardDiff.Partials((1.0,))) for _ in 1:n]
            Rd = Vector{D}(undef, n)
            Residuals.residual!(Rd, δd, st, old, sc, cfg, bc, L, dt, θ)
            @test all(value(Rd[i]) === R[i] for i in 1:n)
            # memoized (warm cache) residual is bit-identical to the cold one
            R2 = zeros(n); R3 = zeros(n)
            Residuals.residual!(R2, δ0, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)   # fills cache
            Residuals.residual!(R3, δ0, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)   # hits
            @test all(R2[i] === R[i] for i in 1:n)
            @test all(R3[i] === R[i] for i in 1:n)

            # (ii) J·v: memoized == unmemoized bit-for-bit; AD vs central FD on every row (nkcheck)
            v = [0.7 * sin(1.3 * i + 0.5) + 0.3 * cos(0.7 * i) for i in 1:n]; v ./= norm(v)
            Jv0 = zeros(n); Jv1 = zeros(n)
            NewtonKrylov.jv_ad!(Jv0, v, st, old, sc, cfg, bc, L, dt, θ)
            NewtonKrylov.jv_ad!(Jv1, v, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)
            @test all(Jv0[i] === Jv1[i] for i in 1:n)
            chk = nkcheck(st, old, cfg, bc, dt, θ)
            @test chk.max_rel_err < 1e-5

            # (iii) atom-solve counts per zone (Residuals._atom_solves = (Float64, Dual) counters)
            cnt() = (Residuals._ATOM_SOLVES_F64[], Residuals._ATOM_SOLVES_DUAL[])
            c0 = cnt()
            Residuals.residual!(R, δ0, st, old, sc, cfg, bc, L, dt, θ)            # cold Float64 residual
            c1 = cnt()
            @test (c1[1] - c0[1]) / nz <= 1                                        # ≤ 1 Float64 solve / zone
            @test (c1[1] - c0[1]) + (c1[2] - c0[2]) <= nz * (θ == 1.0 ? 1 : 2)     # base pass is the only solve (+ n-state at θ≠1)
            Residuals.residual!(R, δ0, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)
            c2 = cnt()
            Residuals.residual!(R, δ0, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre)   # warm
            c3 = cnt()
            @test (c3[1] - c2[1]) / nz <= 1
            @test θ != 1.0 || (c3[1] - c2[1]) + (c3[2] - c2[2]) == 0                 # θ = 1: no solve at all on a hit
            if θ == 1.0
                # band assembly: no Float64 solves; zone EOS solves only on passes with live partials
                # (was 30 Float64 + 92 Dual per zone before the dedupe)
                nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 40)
                pre2 = Residuals.precomp_nuc_eos(st, old, cfg, θ)
                c4 = cnt()
                NewtonKrylov.assemble_band!(nk, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre2)
                c5 = cnt()
                @test c5[1] - c4[1] == 0
                @test (c5[2] - c4[2]) / nz < 60
                # band is the same with and without a pre-filled memo
                nk2 = NKWorkspace(L.neqn, nz + 1; max_gmres = 40)
                NewtonKrylov.assemble_band!(nk2, st, old, sc, cfg, bc, L, dt, θ; eos_nuc_pre = pre2)
                @test all(nk2.E[m] == nk.E[m] for m in 1:5)
            end
        end
    end
end
