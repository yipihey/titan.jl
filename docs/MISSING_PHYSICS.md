# Missing Physics & Unbundled External Data Tables in Titan.jl v2

In accordance with the project standard (§0.4: *no invented fits; every rate, cross-section, or coefficient is faithfully reproduced from a published/tabulated source, derived from first principles, or omitted and listed here*), the following physical processes and external data tables are currently omitted from `Titan.jl` v2 rather than approximated by unsourced fits.

| Process / Data | Current Behavior in v2 | Reason Omitted / Missing External Data | Required Published Source / Upgrade Path |
|---|---|---|---|
| **Collision-induced absorption outside the v1 tables** | [Verified binary continuum](verification/h2/cia/README.md) is available with `--cia` in coupled clouds. Older multigroup runs omit it. LTE stellar tables are separate. | External spectra have finite temperature and wavenumber coverage. The H₂–H grid begins at 1,000 K. The v1 extension holds the nearest available coefficient at temperature limits. | Quantify uncertainty from the endpoint prescription, the H₂–H₂ high-temperature join, harmonic opacity resolution and the thermal source assumption. |
| **H₂ line transfer in evolution** | The [coupled cloud](verification/continuum/gain/coupled/long/README.md) uses 63 levels, 231 lines and five collision tables. Each line uses the net extinction of its own group and a Planck shape for the group emissivity. The analytic IR path remains available for runs without the line tables. | [Earlier experiments](verification/h2/evolution/README.md) used one IR mean for all lines. The current group treatment still lacks monochromatic continuum data, electron-impact collision rates and explicit stellar line illumination. | [Check the band approximation](verification/continuum/gain/coupled/README.md) in opaque and dissociating gas. Verify spatial and temporal refinement, external illumination and cumulative energy balance. |
| **Near-dissociation H₂ bound states in partition function** (`FreeEnergyEOS.H2_BOUND_LEVELS`) | Uses Huber & Herzberg (1979) Dunham expansion (258 bound states). [Z_Dunham / Z_ExoMol](verification/continuum/gain/coupled/long/chemistry/dissociation/README.md) is 1.02080 at 4000 K and 1.04785 at 6000 K. | ExoMol RACPPK `1H2__RACPPK.states` (302 bound states, Komasa et al. 2011 / Roueff et al. 2019) is not bundled. | Bundle `1H2__RACPPK.states` and replace `H2_BOUND_LEVELS` directly. |
| **Electron–nucleus neutrino-pair bremsstrahlung & recombination neutrinos** (`Neutrinos.q_brem`) | `q_pair`, `q_photo` (Table 2), and `q_plasma` (Eq. 4.11) reproduce Itoh et al. (1996, ApJS 102, 411) §§2–4 faithfully. `q_brem` returns `0`; recombination neutrinos (§6) are not implemented. | Itoh+96 §5.2–5.5 liquid-metal & crystalline lattice Tables 3–11 are not bundled in machine-readable form; bremsstrahlung is subdominant in Pop III stars, SMS, and PISN cores. | Import Itoh et al. (1996) CD-ROM tables / §5–§6 routines (e.g. from MESA/sneut5 verified tables). |
| **Resonant Lyman-α momentum transfer / radiation pressure** (`LyaPressure.jl`, `cfg.radiation.lya_pressure`) | `lya_doppler_width`, `lya_sigma0_av`, exact Weideman (1994) Voigt `voigt_H`, and exact derived Irons (1979, JQSRT 22, 1, Eq. 6) Voigt single-flight escape probability `voigt_escape_prob` / `lya_escape_prob` are provided; the previous ad-hoc `M_F` / `f_band = 0.15` momentum multiplier has been removed. | Accurate resonant Lyα momentum deposition requires multi-frequency Fokker–Planck or Monte Carlo radiative transfer (e.g., Smith et al. 2017, MNRAS 464, 2963). | Implement frequency-resolved Lyα Fokker–Planck transport coupled to the momentum equation. |
| **3D / isotropic H₂ Lyman–Werner column density** (`Residuals.jl`, `PrimordialNet.jl`) | `N_H2_col` is accumulated radially outward (`Σ_{m ≥ k} n_H2[m] Δr[m]`), a radial approximation to attenuation in an external field, using Wolcott-Green, Haiman & Bryan (2011) `f_sh(N_H2, T)` applied once in `PrimordialNet` with the actual LW group width `Δν_lw`. | 1D spherical geometry does not compute multi-ray/6-ray directional columns for internal LW sources. | Add angular tangent-ray LW column integration if modeling internal UV sources embedded in molecular clouds. |

## Lyman–Werner angular source and Raman exchange

In the [shielding audit](verification/z19-ion-secant/characteristics/coupled/restart/transition/mixed/through254/README.md#does-the-chemistry-have-a-matching-photon-term),
changing only the H₂ column changed all 1,400 molecular residuals.
The gas and six radiation energy rows stayed fixed. The shielded
reaction therefore lacks a matching direct energy transfer in this
solver. The earlier exterior illumination treatment removes photons
and accounts for fluorescence but lacks the inverse process needed
in a thermal field. Verify the forward and reverse terms together
before using this prescription for stellar irradiation.

In the [Run 66 audit](verification/z19-ion-secant/characteristics/coupled/restart/through130/lw/solver/moments/README.md),
the angular sweep and the material energy exchange give different
zeroth moments at the same radiation energy. The net atomic line
term enters the energy equations. Its emission and absorption need
to be accounted for consistently in the angular solution.

[MultigroupOpacity](../src/opacity/MultigroupOpacity.jl) includes
H(1s) Rayleigh and Raman extinction in the harmonic transport mean
for this band. The tabulated Raman part does not drive a corresponding
pair of group energy sources in the audited solver. The archived
[v1 transport](../archive/julia/MGRad.jl) defines forward and reverse
Raman pairs and adds opposite transfers to their two groups. Check the
group edges, populations, detailed balance, photon energy partition
and overlap with two-photon emission before recovering that treatment.
Extinction alone does not establish the redistribution rate. The
angular sensitivity experiment leaves those transfers absent.

## Unresolved convection during primordial collapse

The z = 19 pilot stopped before protostar formation while the first
shell was rapidly gaining heat from cooler gas. The time-dependent
convection model uses the same radiative loss expression for
buoyancy and heat flux. Its equivalence to the steady mixing-length
flux assumes local velocity equilibrium. At the last accepted step
the innermost turbulent speed was 223 times its local equilibrium
value. The [saved-state comparison](verification/continuum/gain/coupled/long/chemistry/dissociation/acoustic/README.md#what-the-steady-convection-test-can-establish)
shows how the sign depends on the treatment of parcel losses in this
regime. The applicability of equilibrium radiation in the heat capacity
also needs validation. Keep this limitation visible when interpreting
the collapse and comparing numerical refinements.

## Lyman-line escape in the collisional–radiative atoms (`ModelAtom.solve_atom_qss` / `solve_cr_triplet`)

Every resonance line (`1s → np`, H I and He II; the He I resonance lines) receives the derived slab-averaged
**Voigt single-flight escape probability** `β_V(τ₀, a_v)` (Irons 1979, JQSRT 22, 1, Eq. 6; Weideman 1994,
SIAM J. Numer. Anal. 31, 1497 Voigt profile `H(a, x)`), evaluated at each line's own thermal line-center
optical depth `τ₀ = N_col σ₀(T)` and natural radiative damping parameter `a_v(T) = Γ_u / (4π Δν_D(T))`,
transitioning `C²`-smoothly into the exact Lorentz-wing asymptote `(2/π^(1/4)) √(a_v / τ₀)` for `a_v τ₀ ≥ 10⁴`
(`LyaPressure.voigt_escape_prob`). Across multi-zone hydro domains (`Residuals.jl`, `Trbdf2.jl`,
`EnergyLedger.jl`), `N_col_H`, `N_col_He1`, and `N_col_He2` are **accumulated radially outward**
(`N_col_s[k] = Σ_{m ≥ k} n_s[m] Δr[m]`, matching `N_H2_col`), with full non-local Dual partials in the
Newton–Krylov residual and consistent overlying columns in the TDC linear-response block.

Remaining limitations of the escape-probability approximation: (i) multi-zone resonant frequency redistribution
(partial frequency redistribution / spatial diffusion of Lyα photons between neighboring zones) is not
modeled—photons are treated in the single-flight escape approximation using the outward radial column;
(ii) dust absorption of resonant photons is omitted (primordial `Z = 0` scope). Upgrade path: coupled
multi-frequency Fokker–Planck or Monte Carlo Lyα radiative transfer.

## Rate-fit discontinuities

Two primordial rate coefficients are published piecewise fits that are discontinuous at their switch temperatures; they are implemented as published and are deliberately not smoothed:

- `k_hm_hp_h2p` (`src/kinetics/PrimordialNet.jl` ~L521): switch at 8000 K, relative jump about -0.75 %.
- `k_hm_attach` fit: removed (v2-prod); H⁻ attachment is the John (1988) Milne rate for every `ng`.

The x_H2 residual therefore has steps of that size in T. An `nkcheck` state placed exactly on a switch temperature (e.g. T = 8000 or 6000 K) fails the AD-vs-FD gate on the x_H2 row (about 1e-2) because the central difference straddles the step, not because of an AD defect; off the switches (T = 8123.4, 6234.5 K) that row agrees to about 6e-10.

Related: states with exactly zero advective velocity (`u = 0`, Eulerian) sit on the upwind branch `value(v_adv) >= 0` of `MeshMotion.vanleer_face` and on the limiter/artificial-viscosity branches, giving a constant ~3e-5 AD/FD mismatch in the energy row; `nkcheck` states should use a non-degenerate `u` profile.

## EOS (`FreeEnergyEOS`, `LteCache`) — known limitations (v2-r4-eos audit & v2-r5 update)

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
2. **`LteCache` high-density region (`log10 ρ > 1.5`, fixed in v2-r5).** Previously, `LteCache.lte_eos`
   blended into `eos_full_ion` across `lρ ∈ [1.5, 2.0]` at all `T`, causing 3–13 % errors in `P` and `e`
   for cold dense gas (`T ≤ 10⁵ K`, where He is singly ionized `He⁺` rather than `He⁺⁺`). In v2-r5,
   `LteCache.lte_eos` transitions `C²`-smoothly into exact `FreeEnergyEOS.eos_lte_up` (1-level IFT
   `ForwardDiff.Dual`-generic direct solve) for `lT ≤ 6.0` and into `eos_full_ion` only across
   `lT ∈ [6.0, 6.3]` where `eos_full_ion` agrees with `eos_lte` to `< 2.6 × 10⁻⁸` (verified in
   `test_section3_hygiene.jl`).
3. **Metal block (Z > 2) is an aggregated mean-field, not per-species.** Heavy metals (`Z > 2`) are solved
   with explicit multi-stage NIST/CRC ionization inside `FreeEnergyEOS.equilibrate_comp` (and in coupled
   non-LTE `:primordial_coupled` via `FreeEnergyEOS.metal_ions_fixed_hhe` at the local kinetic `n_e`). The Coulomb shifts of all metals are
   computed from the aggregated ionized-metal moments (`n_I_ion`, `ne_I`, `S53`, linear mixing), so the stage
   distribution of a trace metal depends on the *relative* composition of the metals (and, at Γ ≫ 1, on which
   heavy species are stripped: shifts of 10²–10³ kT, with several self-consistent branches). The solver
   (`equilibrate_comp`) solves the metal-free H/He state first (identical to Z = 0 for a trace load), then adds the
   metals by slaved fixed point + full Newton; only if that fails are the single-metal branches used as starts
   (lowest `f_total` wins). Per-species (non-aggregated) trace-metal shifts would be a model change and are not
   implemented.
