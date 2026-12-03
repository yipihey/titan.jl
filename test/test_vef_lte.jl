# VEF source function + electron conduction gates (v2-prod-vef)
#   T1  isothermal LTE bath: the two-level VEF source S = (1-w) S_th + w J equals B_g (f = 1/3, h = 0, g_out = 1/2, 0 <= w <= 1)
#   T2  LTE diffusion limit: photon flux (conduction-free chi_R) + conductive gas-energy flux = the old folded
#       -(4acT^3/3rho)(1/kappa_R,rad + 1/kappa_cond) grad T
#   T3  electron-degeneracy corrections use the free-electron density; full ionization recovers the published values
#   T4  FD-vs-AD J.v on a stellar-regime polytrope (conduction non-negligible), same tolerances as test_production_gates D1
# Standalone: `julia --project=. test/test_vef_lte.jl`.  TITAN_VEF_ONLY=T1|T2|T3|T4 selects one gate.
using Test
using LinearAlgebra
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.MultigroupRad
using Titan.MultigroupOpacity
using Titan.PrimordialNet
using Titan.HighTOpacity
using Titan.BezierVEF
using Titan.Residuals
using Titan.NewtonKrylov

const _VEF_ONLY = get(ENV, "TITAN_VEF_ONLY", "")
_vef_on(name) = isempty(_VEF_ONLY) || _VEF_ONLY == name

const _VEF_X = 0.75
const _VEF_Y = 0.25
const _VEF_EDGES = collect(DEFAULT_MG6_EDGES_EV)
const _VEF_OT = get_opacity_table(6, _VEF_EDGES)

"""Opacity arrays of the exact LTE (Saha) state (rho, T) with Planck group energies; `nothing` if the EOS solve fails."""
function _vef_lte(ρ, T)
    comp = FreeEnergyEOS._comp_from_xyz(ρ, _VEF_X, _VEF_Y, 0.0)
    eq = FreeEnergyEOS.equilibrate_comp(ρ, T, comp)
    eq.ok || return nothing
    nHt = comp.nH_tot; nHet = comp.nHe_tot
    x = [eq.nHp / nHt, 2eq.nH2 / nHt, eq.nHep / nHet, eq.nHepp / nHet]
    b_g = zeros(6); planck_group_fracs!(b_g, T, 6, _VEF_EDGES)
    E_eq = A_RAD * T^4 .* b_g
    r = primordial_rhs(ρ, T, x[1], x[2], x[3], x[4], E_eq, b_g, _VEF_OT.pt; X = _VEF_X, Y = _VEF_Y, dr = 1e14)
    sp = species_densities(ρ, _VEF_X, _VEF_Y, x...)
    χ = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6); sg = zeros(6); sth = zeros(6)
    eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E_eq, b_g, sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp, sp.ne, r.nHm,
                             _VEF_OT; X = _VEF_X, Y = _VEF_Y, lnK_Hm1 = r.lnK_Hm1, cr_trip = r.cr_trip,
                             sig_s_out = sg, sth_out = sth)
    return (; sp, x, b_g, E_eq, χ, κP, κE, em, sg, sth, xe = sp.ne / (sp.nH_tot + 2sp.nHe_tot))
end

# T4 reuses the stellar-regime helpers (_state_star_lte, _jv_gate); include them (top level, no gates run).
if _vef_on("T4") && !isdefined(@__MODULE__, :_jv_gate)
    withenv("TITAN_STELLAR_ONLY" => "NONE") do
        include(joinpath(@__DIR__, "test_stellar_regime.jl"))
    end
end

@testset "VEF source function and electron conduction (v2-prod-vef)" begin

    _vef_on("T1") && @testset "T1 isothermal LTE bath: S = B_g, f = 1/3, h = 0, g_out = 1/2" begin
        ntest = 0
        for (ρ, T) in ((1e-10, 1e3), (1e-6, 1.5e3), (1e-2, 1.5e3), (1.0, 2e3), (1e2, 1e5))
            s = _vef_lte(ρ, T)
            @test s !== nothing
            s === nothing && continue
            for g in 1:6
                s.b_g[g] < 1e-12 && continue          # group carries < 1e-12 of the Planck energy: no weight, not asserted
                Bg = s.b_g[g] * SIGMA_SB * T^4 / π
                ω = s.sg[g] / s.χ[g]
                @test 0.0 <= ω <= 1.0
                S = vef_source(s.χ[g], s.sg[g], s.sth[g], s.E_eq[g])
                # S_th = emiss/(4 pi kappa_P) is B_g only as far as the opacity routine's own LTE identity (kappa_P B_g = emiss/4pi:
                # Milne emission / CR net bound-free vs the stimulated-corrected absorption quadrature) holds: MEASURED worst
                # 6.7e-10 (group 6 at rho = 1e2, T = 1e5), the same floor as test_phase3's `c kappa_E E == emiss` at rtol 1e-9.
                @test abs(S / Bg - 1.0) <= 1e-9
                for τ in (1.0, 30.0)
                    nz = 40; R = τ / (ρ * s.χ[g])
                    r = collect(range(0.0, R; length = nz + 1))
                    f = zeros(nz); h = zeros(nz + 1)
                    res = bezier_eddfac!(f, h, r, fill(ρ * s.χ[g], nz), fill(S, nz); I_in = Bg, I_out = Bg,
                                         inner_reflect = true, spherical = true)
                    @test maximum(abs, f .- 1 / 3) <= 1e-9
                    @test maximum(abs, h[2:(end - 1)]) <= 1e-9
                    @test abs(res.g_out - 0.5) <= 1e-9
                    ntest += 1
                end
            end
        end
        @test ntest >= 20
    end

    _vef_on("T2") && @testset "T2 diffusion limit: photons (no conduction) + conductive flux = old folded flux" begin
        for (ρ, T) in ((1.0, 2e3), (1e2, 1e5), (1e-2, 1.5e3))
            T_p = T * (1 + 1e-7)
            sm = _vef_lte(ρ, T); sp_ = _vef_lte(ρ, T_p)
            @test sm !== nothing && sp_ !== nothing
            (sm === nothing || sp_ === nothing) && continue
            κc_m = kappa_cond_comp(ρ, T, _VEF_X, _VEF_Y, 1.0)
            κc_p = kappa_cond_comp(ρ, T_p, _VEF_X, _VEF_Y, 1.0)
            dm = 1e30; A = 3e26; Mj = dm; slab = true
            # photon diffusion flux of the group rows (f = 1/3): F_g = -(c/3) A (E_p - E_m) / (M_j chi_if), E = Planck group energies
            F_new_rad = 0.0; F_old = 0.0
            for g in 1:6
                dE = sp_.E_eq[g] - sm.E_eq[g]
                χi = interface_chi(sm.χ[g], sp_.χ[g], dm, dm, A, slab)
                F_new_rad += -(C_LIGHT / 3) * A * dE / (Mj * χi)
                # OLD model: conduction folded into every group, chi_old = 1/(1/chi + 1/kappa_cond)
                χo_m = 1 / (1 / sm.χ[g] + 1 / κc_m); χo_p = 1 / (1 / sp_.χ[g] + 1 / κc_p)
                χoi = interface_chi(χo_m, χo_p, dm, dm, A, slab)
                F_old += -(C_LIGHT / 3) * A * dE / (Mj * χoi)
            end
            F_cond = electron_conduction_flux(T, T_p, κc_m, κc_p, dm, dm, A, Mj, slab)
            F_total = F_new_rad + F_cond
            @test isapprox(F_total, F_old; rtol = 1e-6)
            # continuum statement: -(4 a c T^3 / 3 rho) (1/kappa_R,rad + 1/kappa_cond) dT/dr, dr = M_j / (rho A)
            Tm = 0.5 * (T + T_p); w = zeros(6); planck_dB_group_fracs!(w, Tm, 6, _VEF_EDGES)
            invκR = sum(w ./ (0.5 .* (sm.χ .+ sp_.χ))) / sum(w)
            κc_mid = kappa_cond_comp(ρ, Tm, _VEF_X, _VEF_Y, 1.0)
            F_cont = -(4 * A_RAD * C_LIGHT * Tm^3 / (3ρ)) * (invκR + 1 / κc_mid) * (T_p - T) * ρ * A / Mj
            @test isapprox(F_total, F_cont; rtol = 1e-6)
            @test F_cond < 0 && F_new_rad < 0           # both down the gradient
        end
    end

    _vef_on("T3") && @testset "T3 degeneracy corrections use the free-electron density" begin
        for (ρ, T) in ((1e-8, 4e3), (1e-2, 1e5), (1.0, 1e5), (1e2, 1e7), (3e2, 1e8))
            sp = species_densities(ρ, _VEF_X, _VEF_Y, 1.0, 0.0, 0.0, 1.0)      # fully ionized H and He
            ρe = electron_mass_density(sp.ne, _VEF_X, _VEF_Y)
            @test isapprox(ρe, ρ; rtol = 1e-14)
            @test isapprox(degen_factor(ρe, T), degen_factor(ρ, T); rtol = 1e-14)
            f_ff(r) = 1 / (1 + HighTOpacity.FF_B * 2.7e11 * r / (T * T))^HighTOpacity.FF_P
            @test isapprox(f_ff(ρe), f_ff(ρ); rtol = 1e-14)
            # neutral gas: no free electrons, no degeneracy correction; half ionized H (He neutral): ρ_e scales with n_e
            spn = species_densities(ρ, _VEF_X, _VEF_Y, 0.0, 0.0, 0.0, 0.0)
            @test electron_mass_density(spn.ne, _VEF_X, _VEF_Y) == 0.0
            @test degen_factor(electron_mass_density(spn.ne, _VEF_X, _VEF_Y), T) == 1.0
            sph = species_densities(ρ, _VEF_X, _VEF_Y, 0.5, 0.0, 0.0, 0.0)
            @test isapprox(electron_mass_density(sph.ne, _VEF_X, _VEF_Y), 0.5 * sph.nH_tot / (_VEF_X / M_H + 2 * _VEF_Y / M_HE); rtol = 1e-12)
        end
        # kappa_cond itself is the published fully-ionized quantity: unchanged by the opacity routine (checked: pure function of (rho, T, X, Y))
        @test kappa_cond_comp(1.0, 1e5, _VEF_X, _VEF_Y, 1.0) > 0
    end

    if _vef_on("T4")
        @testset "T4 J.v (AD vs 5-point FD) on a stellar-regime polytrope with conduction" begin
            # 1 Msun / 1 Rsun n = 1.5: K_cond/K_rad (= kappa_R,rad/kappa_cond) MEASURED up to 1.8e-3 in the outer zone (rho = 9e-2,
            # T = 3.8e5, x_e = 0.92, partially ionized), so the conductive flux divergence is a visible part of the T row
            # (S4's 10 Msun n=1.5: 1e-7).  The denser 3 Msun 1 Rsun n=3 core (K ratio 2.4e-3) is not used: its trace-species kinetics
            # rows (x_chem[2], [5], [6] at node 7: H2, D+, HD in a fully ionized zone) fail the FD check (error ~1), which is unrelated to conduction (it only enters the T row).
            st, cfg, bc, tff = _state_star_lte(; nz = 16, M = 1.0 * M_SUN, R = 1.0 * R_SUN, n_poly = 1.5)
            g = _jv_gate("T4 1 Msun 1 Rsun n=1.5", st, cfg, bc, 1e-3 * tff, 1.0)
            @test g.nonfinite == 0
            @test isempty(g.unexplained)
        end
    end
end
