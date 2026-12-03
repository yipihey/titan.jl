# Titan.jl v1 → v2 parity (`V1_PARITY.md`)

Every number below is quoted from an `@test` at HEAD of this branch (file : testset). Nothing is quoted
from code output. Classes: **PUB** = asserted against a published value or analytic solution;
**SMOKE** = short run, does not reach the title physics, only finiteness/sign/conservation assertions;
**INT** = internal consistency (no external reference). Omitted physics: see [`MISSING_PHYSICS.md`](MISSING_PHYSICS.md).

## Landmarks (`archive/julia/landmarks/lm01`–`lm08`)

| v1 landmark | Class | What is asserted (file : testset) |
|---|---|---|
| lm01 Ensman (1994) radiative shocks | PUB (RH) + INT + SMOKE | `test_benchmarks_100z.jl : 8.3`: N=1 vs N=6 agree to `< 5e-3` (T, ρ, mass-weighted) and `< 2e-2` (radiation energy); SUBC post-shock T window `650–900 K` (exact strong-shock Rankine–Hugoniot `T_2 = 727.3 K` for Ensman 1994 / Mihalas & Mihalas 1984 / Chatzopoulos & Weide 2019), SUPC `4000–5500 K` (radiatively cooled from adiabatic `8081 K`), plus precursor temperature ordering. |
| lm02 Omukai collapse / J_crit | SMOKE | `test_section3_hygiene.jl`, `test_phase3.jl`: invariance/consistency only. No J_crit sweep. |
| lm03 Iliev06 Test 5 H II region | PUB (band) | `test_cr_atom.jl : 6.5`: `2.3 ≤ r_I ≤ 3.2 kpc` at exact `t = 10.0 Myr`, `0.85 < r_I/r_I_pred < 1.25`, `R_S = 5.4 kpc ± 3 %` (Test 1). `test_cr_atom.jl : 6.9`: Irons (1979) Voigt single-flight escape (`< 5e-4` vs exact integral, Lorentz wing `< 2e-4`) + cumulative outward Lyman columns + `nkcheck max_rel_err < 1e-6`. |
| lm04 Schaerer02 / SH95 Case B | PUB (table) + SMOKE | `test_cr_atom.jl : 6.2`: Storey & Hummer (1995) `α_A`/`α_B` (`rtol 0.01`), `Hβ` (`rtol 0.025`), `Hα` (`rtol 0.07`, `0.035` at `n_lres=8, nmax=40`), `Hα/Hβ` (`rtol 0.052`), `Hγ/Hβ = 0.468` (Osterbrock & Ferland 2006 Table 4.4 / Groves+12 Table 1, `rtol 0.08`), He II `4686`/`1640` (`rtol 0.12`/`0.14`). `test_benchmarks_100z.jl : 8.4`: 10-step, nz=100 ZAMS core-convection onset **smoke test** (`all ok`, finite, `w > 1e3 cm/s` develops; simulated time asserted `≥ 450 s`). No ZAMS grid driver. |
| lm05 Woods17 / Haemmerlé18 SMS | PUB (range) + SMOKE | `8.5a`: **no hydro**; n=3 Lane–Emden + package EOS (`Γ1`, `P`) + `NucNet.eps_nuc` with Chandrasekhar (1964) criterion, `κ = 1.1245`. Asserts `1.8e5 < M_crit(X=0.75) < 2.3e5 M☉` (inside published Woods et al. 2017 ApJ 842 L6 `7.5e4–3.2e5 M☉` and Haemmerlé et al. 2018 MNRAS 474 2757 `1.16e5–2.61e5 M☉`), plus `M_crit(X=0.40) < M_crit(X=0.75)` (INT). `8.5b`, `test_phase2.jl : 7`: **smoke tests** of `:tov_1pn` vs `:newtonian`, target `t = 1.5e4 s` asserted reached; `fac_gr > 1.05 fac_newt`, `umin_gr < umin_newt − 1e6 cm/s`. Contraction to relativistic bounce is not run. |
| lm06 Begelman08 / dark stars | none | Not ported. |
| lm07 Heger02 / Kasen11 PISN | SMOKE | `8.6` (25 BE steps, simulated time asserted `≥ 3.0 s`) and `test_phase2.jl : 8` (35 steps, time `≥ 4.0 s`): `Γ1 < 4/3` at the centre, `u_min < −1e6 cm/s`, `T_c` and `ρ_c` rise, central `O16` mass fraction falls. No explosion. |
| lm08 ABN02 (Science 295, 93) | IC fidelity + SMOKE | `8.7`: IC built from `abn02_red_fig2.csv` reproduces its `n_H(r)` to `< 0.15 dex` and `T(M)`, `f_H2(M)` to `< 1e-6 dex` (digitization + interpolation only, not a physics test); 5-step smoke test with `rel_imbalance < 1e-8`. The distance to `abn02_final_fig2.csv` is **only logged** (the run does not reach the final epoch); no validation against the final curves is claimed. `test_phase4.jl : 3`: nz=24 vs 36 smoke/convergence checks. |

## Core benchmarks

| Benchmark | Class | Asserted (file : testset) |
|---|---|---|
| Sod (Toro exact Riemann) | PUB | `test_benchmarks_100z.jl : 8.1`: L1(ρ), L1(p) `< 0.03`; energy drift `< 1e-11` |
| Noh (spherical) | PUB | `8.2`: shock radius within `5 %` of `|u0|t/3`; post-shock mean ρ/(64ρ0) and T/T_RH within `10 %` |
| s5_zams15 `fb_eps → 0` | INT | `test_section4_5_gates.jl : 3`: fixed `dt = 25 s` (8 steps) `max|T/T0 - 1| < 1e-4` (`1e-4`), `< 1e-7` (`1e-6`), `< 1e-9` (`1e-8`, `1e-10`); `Tc` rtol `1e-9`, `R` rtol `1e-10` at `1e-8`; cold `w = 0` start at `dt = 100 s` with exact `fb_eps = 0.0` converges by plain semismooth Newton on the exact FB rows (no smoothing continuation) and matches `eps = 1e-10 → exact` reference (`|ΔT/T| < 1e-10`, `|Δw| < 1e-6 cm/s`). |
| Thermo / Jacobian consistency | INT | `test_section4_5_gates.jl : 1`: `_zone_conv_thermo` vs `eos_lte_nuc` rtol `1e-10…1e-13`; `nkcheck max_rel_err < 1e-6`, AD repeat error `== 0.0` |
| TR-BDF2 / `:tov_1pn` energy ledger | INT | `test_section4_5_gates.jl : 4`: `rel_imbalance < 1e-7` |
| Restart | INT | `test_section4_5_gates.jl : 5`: 20-step restart bit-identical (`isequal`) |
| Trace-weight / EOS hygiene | INT | `test_section3_hygiene.jl`: cold-dense `LteCache` (`ρ = 50..300`, `T = 1e3..2.5e6 K`) matches direct `eos_lte` (`rtol < 5e-4` in blend, `< 1e-6` for `ρ ≥ 100`) with AD-vs-FD seam error `< 1e-6`; see file for full invariance & isochore checks. |
