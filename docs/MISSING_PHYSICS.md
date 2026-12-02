# Missing Physics & Unbundled External Data Tables in Titan.jl v2

In accordance with the project standard (§0.4: *no invented fits; every rate, cross-section, or coefficient is faithfully reproduced from a published/tabulated source, derived from first principles, or omitted and listed here*), the following physical processes and external data tables are currently omitted from `Titan.jl` v2 rather than approximated by unsourced fits.

| Process / Data | Current Behavior in v2 | Reason Omitted / Missing External Data | Required Published Source / Upgrade Path |
|---|---|---|---|
| **Non-LTE monochromatic H₂–H₂, H₂–He, H₂–H CIA** (`AtomicData.cia_coeffs`) | Returns `(0, 0, 0)` in non-LTE `MultigroupOpacity`. (LTE Rosseland/Planck CIA *is* included in `data/kaptable_stellar.bin.gz`.) | Raw HITRAN / Borysow / Abel+11/12 `.cia` tables are not bundled in the repository. | Bundle HITRAN2019 (Karman et al. 2019, Icarus 328, 160) / Abel et al. (2011, 2012) / Gustafsson & Frommhold (2003) CIA tables and bilinearly interpolate in `(log T, ν)`. |
| **Level-resolved H₂ collisional rates & quadrupole Einstein A-values** (`H2Levels`, `H2Lines`, `cfg.microphysics.include_h2_ali = false`) | Default `include_h2_ali = false`; runtime H₂ cooling and dissociation use published Glover & Abel (2008, MNRAS 388, 1627) Table 8 & Eqs. 13–17 + Hollenbach & McKee (1979) LTE. Calling `h2_populations!` without external tables throws an error. | External Wrathmall, Gusdorf & Flower (2007), Flower & Roueff (1998), Lique (2015), Gerlich (1990), and ExoMol RACPPK (`1H2__RACPPK.{states,trans}`) tables are not bundled. | Supply tabulated WGF07 / Lique15 / Flower–Roueff / ExoMol tables to `build_h2_model` and `h2_populations!`, and couple line cooling implicitly inside the Newton residual. |
| **Near-dissociation H₂ bound states in partition function** (`FreeEnergyEOS.H2_BOUND_LEVELS`) | Uses Huber & Herzberg (1979) Dunham expansion (258 bound states). `Z_Dunham / Z_ExoMol = 0.979` at 4000 K and `0.954` at 6000 K. | ExoMol RACPPK `1H2__RACPPK.states` (302 bound states, Komasa et al. 2011 / Roueff et al. 2019) is not bundled. | Bundle `1H2__RACPPK.states` and replace `H2_BOUND_LEVELS` directly. |
| **Heavy α-chain nuclear rates beyond ²⁸Si (`²⁸Si..⁵⁶Ni`)** (`NucNet.jl`) | Published Caughlan & Fowler (1988, ADNDT 40, 283) rates are active for pp, CNO, 3α, `¹²C(α,γ)¹⁶O`, `¹²C+¹²C`, `¹²C+¹⁶O`, `¹⁶O+¹⁶O`, `¹⁶O(α,γ)²⁰Ne`, `²⁰Ne(α,γ)²⁴Mg`, `²⁴Mg(α,γ)²⁸Si`, plus `⁴He ⇌ 2p+2n`. Links `²⁸Si → ³²S → … → ⁵⁶Ni` are omitted. | JINA REACLIB (Cyburt et al. 2010) / Woosley, Fowler, Holmes & Zimmerman (1978) / Timmes `aprox13` rate tables are not bundled. | Bundle JINA REACLIB 7-parameter `(a₀..a₆)` tables for `²⁸Si(α,γ)³²S` through `⁵²Fe(α,γ)⁵⁶Ni` and `(α,p)(p,γ)` channels. |
| **Electron–nucleus neutrino-pair bremsstrahlung & recombination neutrinos** (`Neutrinos.q_brem`) | `q_pair`, `q_photo` (Table 2), and `q_plasma` (Eq. 4.11) reproduce Itoh et al. (1996, ApJS 102, 411) §§2–4 faithfully. `q_brem` returns `0`; recombination neutrinos (§6) are not implemented. | Itoh+96 §5.2–5.5 liquid-metal & crystalline lattice Tables 3–11 are not bundled in machine-readable form; bremsstrahlung is subdominant in Pop III stars, SMS, and PISN cores. | Import Itoh et al. (1996) CD-ROM tables / §5–§6 routines (e.g. from MESA/sneut5 verified tables). |
| **Resonant Lyman-α momentum transfer / radiation pressure** (`LyaPressure.jl`, `cfg.radiation.lya_pressure`) | `lya_doppler_width`, `lya_sigma0_av`, and exact single-flight `lya_escape_prob` `(1 - e⁻τ)/τ` are provided; the previous ad-hoc `M_F` / `f_band = 0.15` momentum multiplier has been removed. | Accurate resonant Lyα momentum deposition requires multi-frequency Fokker–Planck or Monte Carlo radiative transfer (e.g., Smith et al. 2017, MNRAS 464, 2963). | Implement frequency-resolved Lyα Fokker–Planck transport coupled to the momentum equation. |
| **Partial metal ionization stages (`Z > 2`) in `FreeEnergyEOS`** (`cno_heavy_ions`, `nuc_heavy_ions`) | Heavy metals (`Z > 2`) are treated as fully ionized nuclei with bare PC00/KSDT14 Coulomb screening and NIST ASD / Thomas–Fermi total binding energy. (Exact for primordial `Z = 0` and hot stellar interiors `T ≳ 10⁶ K`; ensures machine-precision agreement between `eos_nonlte_dens` and `f_total`.) | Multi-stage Saha/free-energy minimization for C, N, O, …, Fe ionization states is not yet implemented in `FreeEnergyEOS`. | Add explicit ionization stages for `Z > 2` species into the free-energy minimizer (e.g. OPAL/FreeEOS-style occupation probabilities). |
| **3D / isotropic H₂ Lyman–Werner column density** (`Residuals.jl`, `PrimordialNet.jl`) | `N_H2_col` is accumulated radially outward (`Σ_{m ≥ k} n_H2[m] Δr[m]`), which is exact for an external isotropic LW background attenuated by a spherical cloud, using Wolcott-Green, Haiman & Bryan (2011) `f_sh(N_H2, T)` applied once in `PrimordialNet` with the actual LW group width `Δν_lw`. | 1D spherical geometry does not compute multi-ray/6-ray directional columns for internal LW sources. | Add angular tangent-ray LW column integration if modeling internal UV sources embedded in molecular clouds. |

## Lyman-line escape in the collisional–radiative atoms (`ModelAtom.solve_atom_qss` / `solve_cr_triplet`)

Every resonance line (`1s → np`, H I and He II; the He I resonance lines) receives a single-flight escape probability
`β(τ₀) = (1 − e⁻τ₀)/τ₀` (`LyaPressure.lya_escape_prob`) with `τ₀ = N_col σ₀(T)` evaluated at the **Doppler line centre
only**. Unless the caller passes `N_col_*` explicitly, the column is the **local zone column `n_1s · Δr`** of the zone being solved
(`solve_cr_triplet`: `N_col_H = nH·dr`, `N_col_He2 = nHep·dr`, `N_col_He1 = nHe·dr`). Consequences: (i) photons trapped by the
column *between* the zone and the surface (and across zones, i.e. multi-zone Lyα/Lyβ diffusion and re-absorption in the
neighbouring zones) are not accounted for; for a zone much thinner than the cloud `β` is overestimated and Lyman
photons are treated as escaping that should be trapped; (ii) damping wings (Voigt profile: at large `τ₀` Lyα escapes by diffusion
into the wings, not by the Doppler-core single flight assumed here) are not represented; (iii) there is no
frequency redistribution and no two-photon or dust channel. The result is a local single-flight Case A ↔ Case B
interpolation, validated only for the limiting cases (`N_col = 0`: Case A; `N_col = 10²⁵ cm⁻²`: Case B against
Storey & Hummer 1995) and not for intermediate optical depths in an extended medium. Upgrade path: cumulative
(outward) Lyman-line columns across zones as already done for the H₂ Lyman–Werner column, with a Voigt-profile
escape probability (citation to be verified on ADS/SciX before use).

## Rate-fit discontinuities

Two primordial rate coefficients are published piecewise fits that are discontinuous at their switch temperatures; they are implemented as published and are deliberately not smoothed:

- `k_hm_hp_h2p` (`src/kinetics/PrimordialNet.jl` ~L521): switch at 8000 K, relative jump about -0.75 %.
- `k_hm_attach` (`src/kinetics/PrimordialNet.jl` ~L488, `ng = 0` path only): switch at 6000 K, relative jump about -0.59 %.

The x_H2 residual therefore has steps of that size in T. An `nkcheck` state placed exactly on a switch temperature (e.g. T = 8000 or 6000 K) fails the AD-vs-FD gate on the x_H2 row (about 1e-2) because the central difference straddles the step, not because of an AD defect; off the switches (T = 8123.4, 6234.5 K) that row agrees to about 6e-10.

Related: states with exactly zero advective velocity (`u = 0`, Eulerian) sit on the upwind branch `value(v_adv) >= 0` of `MeshMotion.vanleer_face` and on the limiter/artificial-viscosity branches, giving a constant ~3e-5 AD/FD mismatch in the energy row; `nkcheck` states should use a non-degenerate `u` profile.

## EOS (`FreeEnergyEOS`, `LteCache`) — known limitations (v2-r4-eos audit)

1. **Plasma phase transition: no Maxwell construction.** The Z = 0 free-energy model has a first-order
   H pressure-ionization (Mott / plasma phase) transition. `P(ρ, T)` is discontinuous across the transition
   line and **no Maxwell construction is applied**; the equilibrium returned is the lowest total free energy
   `f_total` among the converged minima found (init + 5 fixed seeds). Where several minima coexist (metastable
   branches), a single `T`-step across the line changes `ln P` by 0.3–0.7. Measured location (primordial
   X = 0.75, Y = 0.25; `P`, `e`, `Γ₁` are all discontinuous there):

   | ρ [g cm⁻³] | T range with ≥ 2 converged minima | first-order jump of the lowest-f branch (T_lo → T_hi, Δln P) |
   |---|---|---|
   | ≤ 0.3 | none | none (single minimum) |
   | 0.5 | 1.70e4 K only (critical point) | none |
   | 0.6 | 1.48e4 – 1.58e4 K | 1.514e4 → 1.549e4 K, −0.27 |
   | 0.7 | 1.15e4 – 1.51e4 K | 1.318e4 → 1.349e4 K, −0.38 |
   | 0.8 | 7.1e3 – 1.41e4 K | 1.072e4 → 1.097e4 K, −0.49 |
   | 1.0 | 1.9e3 – 1.29e4 K | 6.03e3 → 6.17e3 K, −0.66 |
   | 1.5 | ≤ 1e2 – 1.05e4 K | 9.1e2 → 9.3e2 K, −0.56 |
   | 2, 3 | ≤ 1e2 – 8.7e3 K, ≤ 1e2 – 5.6e3 K | transition below 1e2 K (cold branch metastable above) |
   | ≥ 5 | none | none (dense branch only) |

   The region is cold dense gas, 0.5 ≲ ρ ≲ 3 g cm⁻³ and T ≲ 1.7e4 K (critical point near ρ ≈ 0.5 g cm⁻³,
   T ≈ 1.7e4 K); the loose region used by the multi-start gate (`ρ > 0.2`, `T < 2e5 K`) contains it.
   `equilibrate_comp` runs the multi-start only for a cold start (`z0 === nothing`); with a warm start `z0` the
   solution stays on the branch of `z0` (hysteresis: |Δ ln P| up to 0.94 between cold and warm start at 32 of 200 points of
   the ρ = 1 isochore, all inside the multi-minima window). Making the selection independent of
   `z0` means running the 6 starts at every call: 1.8–33 ms instead of 0.03 ms (50–1000×) for ρ > 0.2, T < 2e5 K,
   which defeats the warm-start path of the hydro solver, so it is **not** done. Callers that need a
   history-free `P(ρ, T)` must not pass `z0` in the window above.
2. **`LteCache` blend into `eos_full_ion`** (`lρ ∈ [1.5, 2.0]` at all `T`) is accurate only for hot dense gas.
   At `lρ = 2`: relative difference to the direct `eos_lte` is < 1e-8 in P and e only for `T ≳ 1e6 K`
   (2.6e-8 / 4.3e-9 at 1e6 K), 4e-5 at 3e5 K, 3 % (P) / 12 % (e) at 1e5 K and +12 % (P) / +13 % (e) for
   `T ≤ 1e4 K` (He⁺ vs He⁺⁺, e.g. ρ = 100, T = 1e3 K). Cold dense gas above `lρ = 1.5` served from the table
   inherits this error; call `eos_lte` directly there. The table is not restructured.
3. **Metal block (Z > 2) is an aggregated mean-field, not per-species.** The Coulomb shifts of all metals are
   computed from the aggregated ionized-metal moments (`n_I_ion`, `ne_I`, `S53`, linear mixing), so the stage
   distribution of a trace metal depends on the *relative* composition of the metals (and, at Γ ≫ 1, on which
   heavy species are stripped: shifts of 10²–10³ kT, with several self-consistent branches). The solver
   (`equilibrate_comp`) solves the metal-free H/He state first (identical to Z = 0 for a trace load), then adds the
   metals by slaved fixed point + full Newton; only if that fails are the single-metal branches used as starts
   (lowest `f_total` wins). Per-species (non-aggregated) trace-metal shifts would be a model change and are not
   implemented.
