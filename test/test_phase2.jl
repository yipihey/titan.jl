using Test
using ForwardDiff
using LinearAlgebra
using Titan
using Titan.Constants
using Titan.FermiDirac
using Titan.FreeEnergyEOS
using Titan.LteCache
using Titan.NucNet
using Titan.Neutrinos
using Titan.HighTOpacity
using Titan.TDC
using Titan.LinearResponse
using Titan.Mixing
using Titan.MeshMotion

"""Helper: integrate a spherical Lane-Emden / hydrostatic equilibrium model for Phase 2 RHD benchmarks."""
function _build_polytrope_state(nz::Int, M_tot::Float64, R_star::Float64, n_poly::Float64,
                                cfg::TitanConfig;
                                Y_init::Union{Nothing,Vector{Float64}} = nothing,
                                T_scale::Float64 = 1.0,
                                include_rad_eq::Bool = true)
    # Solve Lane-Emden d²θ/dξ² + (2/ξ) dθ/dξ + θ^n = 0 with RK4
    dξ = 0.002
    ξs = Float64[0.0]
    θs = Float64[1.0]
    ϕs = Float64[0.0]
    ξ = 0.0; θ = 1.0; ϕ = 0.0
    for _ in 1:20000
        f1(x, t, p) = p
        f2(x, t, p) = x < 1e-12 ? -1.0 / 3.0 : -(2.0 / x) * p - max(t, 0.0)^n_poly
        k1t = f1(ξ, θ, ϕ);                   k1p = f2(ξ, θ, ϕ)
        k2t = f1(ξ + 0.5dξ, θ + 0.5dξ*k1t, ϕ + 0.5dξ*k1p); k2p = f2(ξ + 0.5dξ, θ + 0.5dξ*k1t, ϕ + 0.5dξ*k1p)
        k3t = f1(ξ + 0.5dξ, θ + 0.5dξ*k2t, ϕ + 0.5dξ*k2p); k3p = f2(ξ + 0.5dξ, θ + 0.5dξ*k2t, ϕ + 0.5dξ*k2p)
        k4t = f1(ξ + dξ, θ + dξ*k3t, ϕ + dξ*k3p);          k4p = f2(ξ + dξ, θ + dξ*k3t, ϕ + dξ*k3p)
        θn = θ + (dξ / 6.0) * (k1t + 2k2t + 2k3t + k4t)
        ϕn = ϕ + (dξ / 6.0) * (k1p + 2k2p + 2k3p + k4p)
        ξ += dξ
        if θn <= 0.0
            # Linear root to exact surface ξ1
            frac = θ / (θ - θn)
            ξ = ξ - dξ + frac * dξ
            push!(ξs, ξ); push!(θs, 0.0); push!(ϕs, ϕ + frac * (ϕn - ϕ))
            break
        end
        θ = θn; ϕ = ϕn
        push!(ξs, ξ); push!(θs, θ); push!(ϕs, ϕ)
    end
    ξ1 = ξs[end]
    dθ1 = abs(ϕs[end])
    α  = R_star / ξ1
    ρ_c = M_tot / (4.0 * π * α^3 * ξ1^2 * dθ1)
    K_p = 4.0 * π * G_NEWTON * α^2 / ((n_poly + 1.0) * ρ_c^(1.0 / n_poly - 1.0))

    nn = Y_init === nothing ? 0 : NucNet.NS
    st = SimState(nz, cfg; nnuc = nn)
    # Keep outer boundary at 0.96 R_star so surface density & temperature are well-resolved
    st.r .= collect(range(0.0, 0.96 * R_star; length = nz + 1))

    lte_tab = cfg.microphysics.eos == :free_energy && Y_init === nothing ?
        get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : nothing

    for k in 1:nz
        rc = 0.5 * (st.r[k] + st.r[k + 1])
        ξc = rc / α
        idx = clamp(searchsortedlast(ξs, ξc), 1, length(ξs) - 1)
        frac = (ξc - ξs[idx]) / max(ξs[idx + 1] - ξs[idx], 1e-30)
        θc = max((1.0 - frac) * θs[idx] + frac * θs[idx + 1], 1e-4)
        ρk = ρ_c * θc^n_poly
        Pk = K_p * ρk^(1.0 + 1.0 / n_poly)
        st.rho[k] = ρk
        if Y_init !== nothing
            st.Y_nuc[:, k] .= Y_init
        end
        # Invert P_tot(ρ, T) = P_gas(ρ, T) + (include_rad_eq ? a T^4 / 3 : 0) = Pk via bisection
        loT = 1e3; hiT = 3e10
        Yk = Y_init === nothing ? nothing : view(st.Y_nuc, :, k)
        for _ in 1:80
            mid = sqrt(loT * hiT)
            pg, _, _ = eval_eos(ρk, mid, cfg; Y_nuc = Yk, lte_tab)
            pt = pg + (include_rad_eq ? A_RAD * mid^4 / 3.0 : 0.0)
            if pt < Pk
                loT = mid
            else
                hiT = mid
            end
        end
        Tk = sqrt(loT * hiT) * T_scale
        st.T[k] = Tk
        if cfg.radiation.enabled
            b_g = Vector{Float64}(undef, cfg.radiation.ngroups)
            Titan.MultigroupRad.planck_group_fracs!(b_g, Tk, cfg.radiation.ngroups, cfg.radiation.edges_ev)
            for g in 1:cfg.radiation.ngroups
                st.E[g, k] = max(A_RAD * Tk^4 * b_g[g], 1e-200)
            end
        end
    end
    st.m[1] = 0.0
    for k in 1:nz
        st.m[k + 1] = st.m[k] + st.rho[k] * zone_volume(st.r[k], st.r[k + 1], true)
    end
    # Exact outer boundary pressure matching outer zone
    Yz = Y_init === nothing ? nothing : view(st.Y_nuc, :, nz)
    p_out, _, _ = eval_eos(st.rho[nz], st.T[nz], cfg; Y_nuc = Yz, lte_tab)
    return st, p_out
end

@testset "Titan.jl v2 — Phase 2 Unified EOS, TDC, NucNet, Neutrinos & RHD Benchmarks" begin

    @testset "1. FermiDirac & FreeEnergyEOS Maxwell Consistency, Pairs & SCVH/CMS Regime" begin
        # 1a. Fermi-Dirac electron identities: ∂fe/∂ne = μe, fe - T ∂fe/∂T = Ee, ne μe - fe = Pe
        for (ne, T) in ((1e12, 1e4), (1e24, 1e6), (1e28, 1e8), (1e27, 2e9))
            fe, μe, Pe, Ee = electron_f(ne, T; pairs = true)
            Pe2, Ee2 = electron_pe(ne, T; pairs = true)
            @test isapprox(Pe, Pe2; rtol = 1e-13)
            @test isapprox(Ee, Ee2; rtol = 1e-13)
            dfe_dne = ForwardDiff.derivative(x -> electron_f(x, T; pairs = true)[1], ne)
            dfe_dT  = ForwardDiff.derivative(t -> electron_f(ne, t; pairs = true)[1], T)
            @test isapprox(dfe_dne, μe; rtol = 1e-11)
            @test isapprox(fe - T * dfe_dT, Ee; rtol = 1e-11)
            @test isapprox(ne * μe - fe, Pe; rtol = 1e-12)
        end

        # 1b. FreeEnergyEOS Maxwell relation & exact LTE vs non-LTE agreement across regimes
        for (ρ, T, X, Y) in (
            (1e-10, 300.0,  0.75, 0.25),   # cold molecular H₂
            (1e-8,  1.2e4,  0.75, 0.25),   # partial H ionization
            (1.0,   1.0e5,  0.75, 0.25),   # dense warm H/He (SCVH95/CMS19 pressure-ionization regime)
            (10.0,  2.0e7,  0.70, 0.30),   # stellar interior (arbitrary X != 0.75)
        )
            lte = eos_lte(ρ, T; X, Y, Z = 0.0)
            @test lte.ok
            @test lte.P > 0.0
            @test lte.χρ > 0.0             # strict mechanical stability (convexity)
            @test lte.cV > 0.0
            @test lte.Γ1 > 1.0
            @test lte.e + u_offset(X) > 0.0 # arbitrary X energy zero strictly positive!

            # Maxwell identity: (∂e/∂ρ)_T = (P - T (∂P/∂T)_ρ) / ρ²  =>  ρ² dedρ / P = 1 - χT
            lhs = ρ * ρ * lte.dedρ / lte.P
            rhs = 1.0 - lte.χT
            @test isapprox(lhs, rhs; atol = 1e-10, rtol = 1e-10)

            # Exact non-LTE evaluation at LTE species densities must match eos_lte to machine precision!
            eq = equilibrate(ρ, T; X, Y, Z = 0.0)
            u_nl, p_nl = eos_nonlte_dens(ρ, T, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp)
            @test isapprox(p_nl, lte.P; rtol = 1e-12)
            @test isapprox(u_nl, lte.e; rtol = 1e-12)
        end

        # 1c. Dense cold molecular H₂ pressure metallization & arbitrary X=1.0 / X=0.0 offsets
        @test eos_lte(1e-6, 200.0; X = 1.0, Y = 0.0).e + u_offset(1.0) > 0.0
        @test eos_lte(1e-6, 200.0; X = 0.0, Y = 1.0).e + u_offset(0.0) > 0.0

        # 1d. Relativistic e± pair-instability valley: Γ₁ < 4/3 in C/O PISN core via unified eos_lte_nuc!
        Y_co = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        th_co = thermo_from_up((r, t) -> eos_lte_nuc(r, t, Y_co, NucNet.ZZ, NucNet.AA),
                               1.0e4, 1.5e9; radiation = true)
        @test th_co.Γ1 < 4.0 / 3.0         # genuine pair-instability regime!
        @test th_co.Γ1 > 1.0

        # 1e. Unified multi-stage NIST/CRC metals inside ONE FreeEnergyEOS (zero metal gate / bare shortcut)
        #     Exact Maxwell consistency for Z = 0.02 CNO and C/O/Si/Fe mixtures from 1000 K to 10⁹ K!
        for (ρ, T) in ((1e-6, 1.0e3), (1e-6, 1.5e4), (1e-4, 1.5e5), (1e-2, 6.0e5), (1.0, 5.0e6), (1.0e2, 5.0e4))
            lte_z = eos_lte(ρ, T; X = 0.70, Y = 0.28, Z = 0.02)
            @test lte_z.ok
            @test isapprox(ρ * ρ * lte_z.dedρ / lte_z.P, 1.0 - lte_z.χT; atol = 1e-10, rtol = 1e-10)
            @test isapprox(lte_z.cV, lte_z.cVs; rtol = 1e-10)
        end
        # Cold C/O gas at T = 1000 K is strictly neutral (NOT bare nuclei!)
        eq_co_cold = eos_lte_nuc_full(1e-6, 1.0e3, Y_co, NucNet.ZZ, NucNet.AA)
        @test eq_co_cold.ok
        @test eq_co_cold.hi.ne_I / eq_co_cold.hi.n_I < 1e-15
        @test isapprox(1e-6^2 * eq_co_cold.dedρ / eq_co_cold.P, 1.0 - eq_co_cold.χT; atol = 1e-10, rtol = 1e-10)
        # Density-dependent partial NIST ionization of C/O at T = 1.5e5 K (lower ρ -> higher ionization stage!)
        eq_co_lo = eos_lte_nuc_full(1e-8, 1.5e5, Y_co, NucNet.ZZ, NucNet.AA)
        eq_co_hi = eos_lte_nuc_full(1e-2, 1.5e5, Y_co, NucNet.ZZ, NucNet.AA)
        @test eq_co_lo.ok && eq_co_hi.ok
        z_lo = eq_co_lo.hi.ne_I / eq_co_lo.hi.n_I
        z_hi = eq_co_hi.hi.ne_I / eq_co_hi.hi.n_I
        @test 2.0 < z_hi < z_lo < 7.5
        @test isapprox(1e-8^2 * eq_co_lo.dedρ / eq_co_lo.P, 1.0 - eq_co_lo.χT; atol = 1e-10, rtol = 1e-10)
        @test isapprox(1e-2^2 * eq_co_hi.dedρ / eq_co_hi.P, 1.0 - eq_co_hi.χT; atol = 1e-10, rtol = 1e-10)
        # Dense cold Mott pressure ionization of metals (ρ = 100 g cm⁻³, T = 5e4 K)
        eq_co_mott = eos_lte_nuc_full(1.0e2, 5.0e4, Y_co, NucNet.ZZ, NucNet.AA)
        @test eq_co_mott.ok && eq_co_mott.hi.ne_I / eq_co_mott.hi.n_I > 1.0
        # Hot bare C/O + Si/Fe nuclei + e± pairs at T = 1.5e9 K: exact Maxwell identity
        Y_mix = composition(Dict(:c12 => 0.15, :o16 => 0.45, :si28 => 0.25, :fe52 => 0.15))
        eq_mix = eos_lte_nuc_full(1.0e5, 1.5e9, Y_mix, NucNet.ZZ, NucNet.AA; radiation = true)
        @test eq_mix.ok && eq_mix.Γ1 < 4.0 / 3.0
        @test isapprox(1e5^2 * eq_mix.dedρ / eq_mix.P, 1.0 - eq_mix.χT; atol = 1e-10, rtol = 1e-10)
        # Exact IFT ForwardDiff.gradient vs central FD on eos_lte_nuc(ρ, T, Y_nuc)
        let ρ0 = 1e-4, T0 = 2.0e5, Y0 = copy(Y_mix)
            v0 = vcat(ρ0, T0, Y0)
            f_up(v) = begin
                u, p = eos_lte_nuc(v[1], v[2], view(v, 3:length(v)), NucNet.ZZ, NucNet.AA)
                return u / 1e14 + p / 1e10
            end
            g_ad = ForwardDiff.gradient(f_up, v0)
            for idx in (1, 2, 2 + NucNet.IDX[:c12], 2 + NucNet.IDX[:o16], 2 + NucNet.IDX[:si28], 2 + NucNet.IDX[:fe52])
                h = 1e-6 * v0[idx]
                vp = copy(v0); vp[idx] += h
                vm = copy(v0); vm[idx] -= h
                g_fd = (f_up(vp) - f_up(vm)) / (2.0 * h)
                @test isapprox(g_ad[idx], g_fd; rtol = 1e-7)
            end
        end
        # Loud failures for unsupported Z > 2 metals, and primordial-only fast paths
        @test_throws ErrorException eos_lte_nuc(1e-4, 1e5, [0.05], [9.0], [19.0])   # F (Z=9) unsupported
        @test_throws ErrorException eos_lte_nuc(1e-4, 1e5, [0.02], [30.0], [65.0])  # Zn (Z=30) unsupported
        @test_throws ErrorException eos_full_ion(1e-4, 1e7, 0.70, 0.28, 0.02)
        @test_throws ErrorException get_lte_table(0.70, 0.28, 0.02)
        cfg_prim_bad = TitanConfig(microphysics = MicrophysicsConfig(eos = :free_energy, kinetics = :primordial_coupled,
                                                                     x_primordial = 0.75, y_primordial = 0.25))
        # :primordial_coupled with metals is supported (metal block of the same FreeEnergyEOS; test_eos_unified.jl)
        r_pc = eval_eos(1e-6, 1e4, cfg_prim_bad; Y_nuc = Y_co, x_chem = [0.5, 1e-6, 1e-3, 1e-6])
        @test isfinite(r_pc[1]) && isfinite(r_pc[2]) && r_pc[1] > 0.0

        # 1f. LteCache C² B-spline table accuracy vs direct eos_lte & smooth high-T blend (Z = 0)
        tab = get_lte_table(0.75, 0.25, 0.0)
        for (ρ, T) in ((1e-10, 500.0), (1e-6, 8000.0), (1e-2, 1e5), (1.0, 2e6))
            u_c, p_c = lte_eos(tab, ρ, T)
            lte = eos_lte(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            @test isapprox(p_c, lte.P; rtol = 3e-3)
            @test isapprox(u_c + u_offset(0.75), lte.e + u_offset(0.75); rtol = 3e-3)
        end
    end

    @testset "2. Extended NucNet (pp/CNO/3α/O/Si/⁵⁶Ni + Photodisintegration) & Itoh+96 Neutrinos" begin
        # 2a. Pop III ZAMS core: 3α produces trace ¹²C, igniting CNO cycle at T = 1.2e8 K
        Y_pop3 = primordial_composition(0.75, 0.25)
        ε_0 = eps_nuc(30.0, 1.2e8, Y_pop3)
        @test ε_0 > 0.0
        Y_burn = copy(Y_pop3)
        ε_avg, _, nsub = burn!(Y_burn, 30.0, 1.2e8, 1.0e11)
        @test nsub >= 1
        @test Y_burn[NucNet.IDX[:c12]] + Y_burn[NucNet.IDX[:n14]] > 1e-14 # trace CNO forged from Z=0!
        @test isapprox(xsum_of(Y_burn), 1.0; atol = 1e-11)
        @test eps_nuc(30.0, 1.2e8, Y_burn) > ε_0 # CNO ignition boosts ε_nuc!

        # 2b. Explosive O burning to ²⁸Si via exact CF88 ¹⁶O+¹⁶O & α-chain at T = 3.5e9 K, ρ = 1e6 g cm⁻³
        Y_co = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        ε_o = eps_nuc(1e6, 3.5e9, Y_co)
        @test ε_o > 1e14
        Y_exp = copy(Y_co)
        burn!(Y_exp, 1e6, 3.5e9, 0.5)
        @test Y_exp[NucNet.IDX[:si28]] > 1e-4
        @test isapprox(xsum_of(Y_exp), 1.0; atol = 1e-11)

        # 2c. Exact detailed-balance photodisintegration of ²⁸Si (CF88 ²⁴Mg(α,γ)²⁸Si reverse + ⁴He ⇌ 2p+2n)
        Y_si5 = composition(Dict(:si28 => 1.0))
        @test eps_nuc(1e6, 5.0e9, Y_si5) < -1e11
        Y_si7 = composition(Dict(:si28 => 1.0))
        @test eps_nuc(1e6, 7.0e9, Y_si7) < -1e15
        burn!(Y_si7, 1e6, 7.0e9, 1.0)
        @test Y_si7[NucNet.IDX[:he4]] + Y_si7[NucNet.IDX[:p]] + Y_si7[NucNet.IDX[:n]] > 1e-3
        @test isapprox(xsum_of(Y_si7), 1.0; atol = 1e-11)

        # 2d. ForwardDiff AD-safety of eps_nuc & eps_nu
        dε_dT = ForwardDiff.derivative(t -> eps_nuc(1e5, t, Y_co), 2.5e9)
        @test isfinite(dε_dT) && dε_dT > 0.0

        # 2e. Itoh+96 thermal neutrinos: pair dominance at hot low-ρ, plasmon at dense degenerate, smooth low-T limit
        qp = q_pair(1e4, 1.5e9, 0.5)
        qph = q_photo(1e4, 1.5e9, 0.5)
        qpl = q_plasma(1e7, 3e8, 0.5)
        @test qp > qph && qp > 1e15
        @test qpl > q_pair(1e7, 3e8, 0.5) && qpl > 1e9
        @test eps_nu(1.0, 1e5, 0.5, 1.0) < 1e-18
        @test q_brem(1e4, 1e8, 0.5, 1.0) == 0.0
        dν_dT = ForwardDiff.derivative(t -> eps_nu(1e5, t, 0.5, 4.0), 1.5e9)
        @test isfinite(dν_dT) && dν_dT > 0.0
    end

    @testset "3. HighTOpacity & Stellar Z=0 OPAL Smoothness" begin
        # Electron scattering matches 0.2*(1+X) at moderate T and drops via Klein-Nishina at high T
        @test isapprox(kappa_es_comp(1e-4, 1e6, 0.875), 0.35; rtol = 0.02)
        @test kappa_es_comp(1e-4, 1e9, 0.5) < 0.4 * kappa_es_comp(1e-4, 1e6, 0.5)
        # C/O free-free is stronger than H/He at same (ρ, T) due to Σ Z² Y_i
        @test kappa_ff_comp(1e2, 1e8, 0.5, 3.8) > 3.0 * kappa_ff_comp(1e2, 1e8, 0.5, 1.0)
        # stellar_z0_kappas is smooth and ForwardDiff-safe
        kR, kP, _ = stellar_z0_kappas(1e-4, 5e5, 0.75)
        @test isfinite(kR) && kR > 0.0 && isfinite(kP) && kP > 0.0
        dk_dT = ForwardDiff.derivative(t -> stellar_z0_kappas(1e-4, t, 0.75)[1], 5e5)
        @test isfinite(dk_dT)
    end

    @testset "4. TDC Smoothed FB, Henyey Losses, Telescoping Budget & Conservative Mixing" begin
        # 4a. C∞ smoothed Fischer-Burmeister at marginal onset (0, 0)
        ε = 1e-2
        @test isapprox(fb_smooth(0.0, 0.0, ε), -ε; atol = 1e-15)
        dw = ForwardDiff.derivative(w -> fb_smooth(w, 0.0, ε), 0.0)
        dF = ForwardDiff.derivative(F -> fb_smooth(0.0, F, ε), 0.0)
        @test isapprox(dw, 1.0; atol = 1e-14)
        @test isapprox(dF, 1.0; atol = 1e-14)
        # Root locus: 2 w F = ε²
        @test abs(fb_smooth(10.0, ε^2 / 20.0, ε)) < 1e-14
        @test abs(fb_smooth(ε^2 / 20.0, 10.0, ε)) < 1e-14

        # 4b. Henyey radiative-loss thick & thin limits
        a1, U1 = tdc_ay(1e10, 1e4, 1.0, 1e10, 2e8, 1e-2, 1.0, 1e6) # ω = 1e8 >> 1 (thick)
        _, Ukw = tdc_ay_kw(1e10, 1e4, 1.0, 1e10, 2e8, 1e-2, 1.0, 1e6)
        @test isapprox(U1, Ukw; rtol = 1e-10)
        _, Uthin = tdc_ay(1e6, 1e4, 1.0, 1e10, 2e8, 1e-12, 1e-2, 1e4) # ω << 1 (thin)
        @test isfinite(Uthin) && Uthin > 0.0

        # 4c. Exact telescoping TDC energy budget with outward-positive dmdt
        nz = 10
        r  = collect(range(1e10, 2e10; length = nz + 1))
        Az = [4π * (0.5 * (r[k] + r[k + 1]))^2 for k in 1:nz]
        mzn = fill(1e28, nz); mzo = fill(0.98e28, nz)
        dmdt = [0.0; fill(1e20, nz - 1); 0.0]
        dVdt = fill(1e24, nz)
        G = TDCGeom(nz, r, Az, mzn, mzo, dmdt, dVdt)
        B = TDCBack(fill(1e6, nz + 1), fill(0.1, nz + 1), fill(0.05, nz + 1),
                    fill(1e9, nz + 1), fill(1e-3, nz), fill(1e9, nz))
        w  = [0.0; [1e5 * sin(π * k / nz) for k in 1:(nz - 1)]; 0.0]
        wo = 0.8 .* w
        par = TDCPar()
        Q, _ = tdc_exchange(w, wo, G, B, 1e3, par)
        res, sc = tdc_budget_check(Q, w, wo, G, B, 1e3, par)
        @test abs(res) / sc < 1e-14

        # 4d. Conservative implicit turbulent species mixing
        cfg_m = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian),
            radiation = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, kinetics = :none,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_d = 1.0),
        )
        stm = SimState(12, cfg_m; nnuc = 2)
        stm.r .= collect(range(0.0, 1.2e11; length = 13))
        stm.rho .= 1.0
        stm.w .= [0.0; fill(1e5, 11); 0.0]
        stm.Y_nuc[1, :] .= [k <= 6 ? 0.8 : 0.2 for k in 1:12]
        stm.Y_nuc[2, :] .= 1.0 .- stm.Y_nuc[1, :]
        dm = [stm.rho[k] * zone_volume(stm.r[k], stm.r[k + 1], true) for k in 1:12]
        m1_before = sum(dm .* stm.Y_nuc[1, :])
        m2_before = sum(dm .* stm.Y_nuc[2, :])
        mix_field!(stm.Y_nuc, stm, fill(1e10, 13), cfg_m, 1e6)
        @test isapprox(sum(dm .* stm.Y_nuc[1, :]), m1_before; rtol = 1e-14)
        @test isapprox(sum(dm .* stm.Y_nuc[2, :]), m2_before; rtol = 1e-14)
        @test minimum(stm.Y_nuc) >= 0.0
        @test stm.Y_nuc[1, 1] < 0.8 && stm.Y_nuc[1, 12] > 0.2

        # 4e. Proudman transonic convective drag, parcel thermal-balance tdc_flux MLT identity & optical-depth rad_wt
        par_lp = TDCPar()
        loc_inc = TDC.tdc_local(1.0e5, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 0.0)
        loc_sub = TDC.tdc_local(1.0e5, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 1.0e-16) # m2 = 1e-6
        loc_sup = TDC.tdc_local(1.0e6, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 2.0e-12) # m2 = 2.0
        @test isapprox(loc_sub, loc_inc; rtol = 1e-14)
        @test loc_sup < TDC.tdc_local(1.0e6, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 0.0)
        dloc_dw = ForwardDiff.derivative(w -> TDC.tdc_local(w, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 1.0e-12), 8.0e5)
        dloc_fd = (TDC.tdc_local(8.0e5 + 1.0, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 1.0e-12) -
                   TDC.tdc_local(8.0e5 - 1.0, 2.0e5, 0.1, 0.05, 1.0e9, par_lp, 1.0e-12)) / 2.0
        @test isapprox(dloc_dw, dloc_fd; rtol = 1e-7)

        for U_test in (1.0e-3, 1.0, 1.0e7)
            ρ_t, cP_t, T_t, g_t, δ_t, ℓ_t, HP_t, sup_t = 1.0e-8, 3.5e8, 3.5e4, 1.0e3, 1.0, 1.0e11, 1.0e11, 2.0e-2
            a_t = ℓ_t * sqrt(g_t * δ_t / (8.0 * HP_t))
            w_eq = TDC.tdc_mlt_w(a_t, U_test, sup_t)
            F_tdc_eq = tdc_flux(w_eq, a_t, U_test, sup_t, ℓ_t, ρ_t, cP_t, T_t, HP_t, par_lp)
            F_mlt_eq = TDC.kw_mlt_flux(ρ_t, cP_t, T_t, g_t, δ_t, ℓ_t, HP_t, U_test, sup_t)
            @test isapprox(F_tdc_eq, F_mlt_eq; rtol = 1e-13)
        end
        @test tdc_flux(0.0, 1.0e5, 1.0e6, 1.0e-3, 1.0e10, 1.0e-12, 3.0e8, 3.0e4, 1.0e10, par_lp) == 0.0
        @test ForwardDiff.derivative(w -> tdc_flux(w, 1.0e5, 1.0e6, 1.0e-3, 1.0e10, 1.0e-12, 3.0e8, 3.0e4, 1.0e10, par_lp), 0.0) == 0.0
        # Out-of-equilibrium optically thin (U ≫ 1) parcel flux stays positive and bounded for sup > 0, w > 0
        F_thin_neq = tdc_flux(1.0e6, 1.0e5, 1.0e7, 1.0e-4, 1.0e11, 1.0e-13, 3.0e8, 3.5e4, 1.0e11, par_lp)
        @test 0.0 < F_thin_neq < 1.0
        # δ-free tdc_a0_u identity for δ > 0 and C∞ finiteness across cold non-LTE δ ≤ 0 interfaces
        let ℓ_u = 1.0e11, g_u = 1.0e3, δ_u = 2.5, HP_u = 1.0e11, cP_u = 3.5e8, ρ_u = 1.0e-8, κ_u = 0.4, T_u = 3.5e4, sup_u = 0.02
            a_u, U_u   = TDC.tdc_ay(ℓ_u, g_u, δ_u, HP_u, cP_u, ρ_u, κ_u, T_u)
            a0_u, U0_u = TDC.tdc_a0_u(ℓ_u, g_u, HP_u, cP_u, ρ_u, κ_u, T_u)
            @test isapprox(a0_u^2 * (δ_u * sup_u), a_u^2 * sup_u; rtol = 1e-14)
            @test isapprox(a0_u * U0_u, a_u * U_u; rtol = 1e-14)
            @test isapprox(TDC.tdc_local(1.0e5, a0_u, U0_u, δ_u * sup_u, ℓ_u, par_lp, 1.0e-14),
                           TDC.tdc_local(1.0e5, a_u,  U_u,  sup_u,       ℓ_u, par_lp, 1.0e-14); rtol = 1e-14)
            @test isfinite(a0_u) && isfinite(U0_u) && U0_u > 0.0
            @test isnan(TDC.tdc_a0_u(ℓ_u, g_u, -HP_u, cP_u, ρ_u, κ_u, T_u)[1])
        end

        # Optical-depth parcel radiation-trapping weight rad_wt in LinearResponse
        ρ_lr, T_lr, R_lr = 1.0e-13, 4.0e4, 2.0 * K_BOLTZ / M_H
        d_lr = (; ρ = ρ_lr, T = T_lr, p = ρ_lr * R_lr * T_lr, u = 1.5 * R_lr * T_lr,
                  dp = [R_lr * T_lr, ρ_lr * R_lr, 0.0], du = [0.0, 1.5 * R_lr, 0.0],
                  dS = [0.0 0.0 -1.0e-4])
        th_thick = lresp(d_lr, 1.0e-2; include_rad = true, rad_wt = 1.0)
        th_thin  = lresp(d_lr, 1.0e-2; include_rad = true, rad_wt = 1.0e-12)
        @test th_thick.del > 50.0
        @test isapprox(th_thin.del, 1.0; rtol = 1e-6)
        @test isapprox(th_thin.gam1, 5.0 / 3.0; rtol = 1e-6)

        # 4f. Face-monotone stretched-grid vanleer_face positivity across evacuated spherical cavities
        r_unif  = [0.0, 1.0, 2.0, 3.0]
        rc_unif = [0.5, 1.5, 2.5]
        q_unif  = [1.0, 2.5, 7.0]
        @test isapprox(vanleer_slope(q_unif, r_unif, rc_unif, 2, 3), vanleer_slope(q_unif, rc_unif, 2, 3); rtol = 1e-14)
        q_lin = [3.0 + 7.0 * x for x in rc_unif]
        @test isapprox(vanleer_face(q_lin, r_unif, rc_unif, -1.0, 2, 3), 3.0 + 7.0 * r_unif[2]; rtol = 1e-14)

        r_sph  = [419.30, 535.57, 684.09, 873.79] .* R_SUN
        rc_sph = [cbrt(0.5 * (r_sph[k]^3 + r_sph[k + 1]^3)) for k in 1:3]
        q_cav  = [1.995e-21, 7.918e-14, 3.897e-12]
        qf_cav = vanleer_face(q_cav, r_sph, rc_sph, -3.8e6, 2, 3)
        @test q_cav[1] < qf_cav < q_cav[2]
        dqf_ad = ForwardDiff.derivative(δ -> vanleer_face([q_cav[1], q_cav[2] * exp(δ), q_cav[3]], r_sph, rc_sph, -3.8e6, 2, 3), 0.0)
        dqf_fd = (vanleer_face([q_cav[1], q_cav[2] * exp(1e-6), q_cav[3]], r_sph, rc_sph, -3.8e6, 2, 3) -
                  vanleer_face([q_cav[1], q_cav[2] * exp(-1e-6), q_cav[3]], r_sph, rc_sph, -3.8e6, 2, 3)) / 2e-6
        @test isapprox(dqf_ad, dqf_fd; rtol = 1e-7)
    end

    @testset "5. Hard CI Gates 1-3 on Full Phase 2 Coupled RHD (FreeEnergyEOS + NucNet + Neutrinos + TDC + TOV)" begin
        for ng in (1, 6)
            edges = ng == 1 ? Float64[] : collect(DEFAULT_MG6_EDGES_EV)
            cfg = TitanConfig(
                mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
                hydro = HydroConfig(gravity = :tov_1pn),
                radiation = RadiationConfig(enabled = true, ngroups = ng, edges_ev = edges, t_cmb = 5000.0),
                microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                                  kinetics = :lte, include_deuterium = false,
                                                  include_h2_ali = false, include_nucnet = true,
                                                  include_neutrinos = true),
                convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0),
                solver = SolverConfig(integrator = :trbdf2, dt_init = 1.0, dt_min = 1e-4, dt_max = 1e4),
            )
            Y0 = primordial_composition(0.75, 0.25)
            Y0[NucNet.IDX[:c12]] = 1e-8 / 12.0
            st, p_out = _build_polytrope_state(10, 15.0 * M_SUN, 1.5 * R_SUN, 3.0, cfg; Y_init = Y0)
            st.u .= [0.0; [-1e3 * (j / 10) for j in 1:10]]
            st.w .= [0.0; [1e4 * sin(π * j / 10) for j in 1:9]; 0.0]
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
            old = build_old_stage(st, cfg)
            chk = nkcheck(st, old, cfg, bc, 10.0, 0.5)
            @test chk.max_rel_err < 1e-6
            @test all(e -> e < 1e-6, chk.per_eq_max)
        end

        # Closed-box ETOTMON energy conservation with FreeEnergyEOS + TDC (convection active!) + exact HDF5 restart
        cfg_box = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0),
            solver = SolverConfig(integrator = :be, theta_be = 0.5, dt_init = 10.0, dt_min = 1e-3, dt_max = 1e3),
        )
        st0, _ = _build_polytrope_state(12, 15.0 * M_SUN, 1.5 * R_SUN, 3.0, cfg_box)
        # Steep superadiabatic core perturbation so convection turns on strongly
        st0.T[1:4] .*= 1.12
        for k in 1:12
            st0.E[1, k] = A_RAD * st0.T[k]^4
        end
        st0.w .= [0.0; [5e4 * sin(π * j / 12) for j in 1:11]; 0.0]
        bc_closed = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                                 rad_inner = :reflect, rad_outer = :reflect)
        L = EqLayout(cfg_box)
        nk = NKWorkspace(L.neqn, st0.nz + 1)
        st_prev = copy(st0)
        res = advance_step!(st0, nk, cfg_box, bc_closed, L)
        @test res.ok
        rep = check_step_energy(st_prev, st0, cfg_box, bc_closed, res.dt_used, 0.5)
        @test rep.rel_imbalance < 1e-6

        # Exact bit-identical HDF5 restart with TDC + FreeEnergyEOS
        mktempdir() do dir
            ck = joinpath(dir, "phase2_ck.h5")
            save_checkpoint(ck, st0, cfg_box)
            st_r, cfg_r = load_checkpoint(ck)
            st_a = copy(st0)
            nk_a = NKWorkspace(L.neqn, st_a.nz + 1)
            nk_b = NKWorkspace(L.neqn, st_r.nz + 1)
            for _ in 1:2
                @test advance_step!(st_a, nk_a, cfg_box, bc_closed, L).ok
                @test advance_step!(st_r, nk_b, cfg_r,   bc_closed, L).ok
            end
            @test isequal(st_a, st_r)
        end
    end

    @testset "6. Smoke Test: s5_zams15 Pop III 15 M☉ ZAMS Core Convection (12-Step Onset)" begin
        cfg_zams = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1.0e2, dt_min = 1e-2,
                                  dt_max = 1.0e6, newton_tol = 1e-6, newton_max_iter = 25),
        )
        Y_zams = primordial_composition(0.75, 0.25)
        Y_zams[NucNet.IDX[:c12]] = 1e-9 / 12.0 # Pop III ZAMS CNO trace forged by 3α
        st, p_out = _build_polytrope_state(24, 15.0 * M_SUN, 1.55 * R_SUN, 3.0, cfg_zams; Y_init = Y_zams)
        # Start from ZERO turbulence w = 0 everywhere (exact marginal onset test!)
        fill!(st.w, 0.0)
        # Nuclear-heated superadiabatic core (n=3 has ∇=0.25 < ∇_ad≈0.34; steepen core T so ∇ > ∇_ad cleanly!)
        for k in 1:6
            st.T[k] *= 1.0 + 0.30 * (7 - k) / 6.0
        end
        for k in 1:st.nz; st.E[1, k] = A_RAD * st.T[k]^4; end
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
        L = EqLayout(cfg_zams)
        nk = NKWorkspace(L.neqn, st.nz + 1)
        all_ok = true
        for _ in 1:12
            r = advance_step!(st, nk, cfg_zams, bc, L)
            all_ok &= r.ok
        end
        @test all_ok
        @test all(isfinite, st.T) && all(isfinite, st.rho) && all(isfinite, st.w)
        # Convective core develops smoothly (w_core > 1e3 cm/s) while outer radiative envelope stays quiet
        @test maximum(st.w[2:8]) > 1e3
        @test maximum(st.w[2:8]) > 10.0 * st.w[end - 2]
        @test minimum(st.w) >= -1e-2
    end

    @testset "7. Smoke Test: Woods17 SMS GR Dynamical Contraction (:tov_1pn vs :newtonian, 1.5e4 s)" begin
        function _run_sms(grav_mode::Symbol)
            cfg = TitanConfig(
                mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
                hydro = HydroConfig(gravity = grav_mode),
                radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
                microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                                  kinetics = :lte, include_deuterium = false,
                                                  include_h2_ali = false, include_nucnet = false,
                                                  include_neutrinos = false),
                convection = ConvectionConfig(enabled = false),
                solver = SolverConfig(integrator = :trbdf2, dt_init = 1.0e2, dt_min = 1e-4,
                                      dt_max = 1.0e5, dterr_rtol = 0.05),
            )
            # Compact radiation-dominated 10^5 M_sun SMS (R = 2e13 cm => 2GM/Rc^2 ≈ 0.015, GR-unstable!)
            st, p_out = _build_polytrope_state(24, 1.0e5 * M_SUN, 2.0e13, 3.0, cfg)
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, st.nz + 1)
            rho0 = st.rho[1]
            t_target = 1.5e4
            # Collapse TIMING instead of a ρc snapshot at t_target: after onset the core oscillates and the ρc ratio at a fixed
            # time depends on the oscillation phase (and on the AV), whereas the time at which ρc/ρc0 first reaches 1.5
            # (linear interpolation between accepted steps) orders GR before Newtonian robustly.
            t15 = NaN; nstep = 0; prev_t = st.time; prev_f = 1.0
            while st.time < t_target && nstep < 28
                r = advance_step!(st, nk, cfg, bc, L; dt_cap = t_target - st.time)
                @test r.ok
                nstep += 1
                f = st.rho[1] / rho0
                if isnan(t15) && f >= 1.5
                    t15 = prev_t + (1.5 - prev_f) / (f - prev_f) * (st.time - prev_t)
                end
                prev_t = st.time; prev_f = f
            end
            @test st.time ≈ t_target rtol = 1e-9   # the step cap (28 = ceil(1.2 x 23 measured on this tree; v2-prod 18) must not truncate the run
            return t15, minimum(st.u[2:10]), st.rho[1] / rho0
        end
        t15_newt, umin_newt, fac_newt = _run_sms(:newtonian)
        t15_gr,   umin_gr,   fac_gr   = _run_sms(:tov_1pn)
        @info "SMS GR vs Newtonian: t(ρc/ρc0=1.5) [s]" t_newt = t15_newt t_gr = t15_gr rel_lead = (t15_newt - t15_gr) / t15_newt umin_newt umin_gr fac_newt fac_gr
        @test isfinite(t15_newt) && isfinite(t15_gr)
        # TOV/1PN GR drives faster gravitational contraction than the Newtonian baseline
        @test fac_gr > 1.05 * fac_newt      # original assertion (measured 1.059 phase2 t7, 1.051 in 8.5b); the timing check below is additional
        @test t15_gr < t15_newt
        @test umin_gr < umin_newt - 1.0e6
    end

    @testset "8. Smoke Test: Heger02/Kasen11 PISN C/O Core Contraction (35-Step Pair Instability)" begin
        cfg_pisn = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 0.1, dt_min = 1e-8,
                                  dt_max = 5.0, newton_tol = 1e-6, max_retries = 60),
        )
        Y_co = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        # 80 M_sun C/O core entering the e± pair-instability valley (T_c ~ 1.5e9 K, ρ_c ~ 5e4 g/cm³)
        st, p_out = _build_polytrope_state(18, 80.0 * M_SUN, 3.5e10, 3.0, cfg_pisn; Y_init = Y_co)
        # Verify central core sits genuinely in the Γ₁ < 4/3 pair-instability valley!
        th_c = thermo_from_up((r, t) -> eos_lte_nuc(r, t, view(st.Y_nuc, :, 1), NucNet.ZZ, NucNet.AA),
                              st.rho[1], st.T[1]; radiation = true)
        @test th_c.Γ1 < 4.0 / 3.0

        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
        L = EqLayout(cfg_pisn)
        nk = NKWorkspace(L.neqn, st.nz + 1)

        T_c0 = st.T[1]
        rho_c0 = st.rho[1]
        X_o16_0 = 16.0 * st.Y_nuc[NucNet.IDX[:o16], 1]
        u_min_seen = 0.0
        for _ in 1:35
            r = advance_step!(st, nk, cfg_pisn, bc, L)
            @test r.ok
            u_min_seen = min(u_min_seen, minimum(st.u))
        end
        # Pair instability triggers dynamical infall (u < 0), compressing & heating core to explosive O burning!
        @test u_min_seen < -1.0e6
        @test st.T[1] > T_c0
        # smoke test: 35 BE steps reach t = 4.31 s (measured); assert >= 4.0 s
        @test st.time >= 4.0
        # The run shows BOTH: rho_c rises by x1.97 and the central O16 mass fraction falls to 0.9983 of its
        # initial value, so both are asserted (formerly a disjunction).
        @test st.rho[1] > rho_c0
        @test 16.0 * st.Y_nuc[NucNet.IDX[:o16], 1] < X_o16_0
        @test all(isfinite, st.T) && all(isfinite, st.rho)
    end
end
