# Titan.jl v1 → v2 parity (`V1_PARITY.md`)

Every number below is quoted from an `@test` at HEAD of this branch (file : testset). Nothing is quoted
from code output. Classes: **PUB** = asserted against a published value or analytic solution;
**SMOKE** = short run, does not reach the title physics, only finiteness/sign/conservation assertions;
**INT** = internal consistency (no external reference). Omitted physics: see [`MISSING_PHYSICS.md`](MISSING_PHYSICS.md).

## Landmarks (`archive/julia/landmarks/lm01`–`lm08`)

| v1 landmark | Class | What is asserted (file : testset) |
|---|---|---|
| lm01 Ensman (1994) radiative shocks | INT + SMOKE | `test_benchmarks_100z.jl : 8.3`: N=1 vs N=6 agree to `< 5e-3` (T, ρ, mass-weighted) and `< 2e-2` (radiation energy); post-shock T window `650–900 K` (SUBC) and `4000–5500 K` (SUPC), precursor ordering. The windows are **not** derived from a published number (tolerances being reviewed). |
| lm02 Omukai collapse / J_crit | SMOKE | `test_section3_hygiene.jl`, `test_phase3.jl`: invariance/consistency only. No J_crit sweep. |
| lm03 Iliev06 Test 5 H II region | PUB (band) | `test_cr_atom.jl : 6.5`: `2.3 ≤ r_I ≤ 3.2 kpc`, `0.85 < r_I/r_I_pred < 1.25`, `R_S = 5.4 kpc ± 3 %` (Test 1) at HEAD. **Tolerances being revised** (another agent is editing `test_cr_atom.jl`/`test_rates.jl`). |
| lm04 Schaerer02 / SH95 Case B | PUB (table) + SMOKE | `test_cr_atom.jl : 6.2`: SH95 Hα, Hβ, Hγ/Hβ, α_A, α_B, He II lines with `rtol` 0.01–0.14 at HEAD. **Tolerances being revised.** `test_benchmarks_100z.jl : 8.4`: 10-step, nz=100 onset **smoke test** (`all ok`, finite, convective `w` develops; simulated time asserted `≥ 450 s`). No ZAMS grid driver. |
| lm05 Woods17 / Haemmerlé18 SMS | INT (criterion) + SMOKE | `8.5a`: **no hydro**; n=3 Lane–Emden + package EOS (`Γ1`, `P`) + `NucNet.eps_nuc` with Chandrasekhar (1964) criterion, κ = 1.1245. Asserts `1.8e5 < M_crit(X=0.75) < 2.3e5 M☉`, a literature range (Woods+17 / Haemmerlé+18) not re-verified in this revision, plus `M_crit(X=0.40) < M_crit(X=0.75)` (INT). `8.5b`, `test_phase2.jl : 7`: **smoke tests** of `:tov_1pn` vs `:newtonian`, target `t = 1.5e4 s` asserted reached; `fac_gr > 1.05 fac_newt`, `umin_gr < umin_newt − 1e6 cm/s`. Contraction to relativistic bounce is not run. |
| lm06 Begelman08 / dark stars | none | Not ported. |
| lm07 Heger02 / Kasen11 PISN | SMOKE | `8.6` (25 BE steps, simulated time asserted `≥ 3.0 s`) and `test_phase2.jl : 8` (35 steps, time `≥ 4.0 s`): `Γ1 < 4/3` at the centre, `u_min < −1e6 cm/s`, `T_c` and `ρ_c` rise, central `O16` mass fraction falls. No explosion. |
| lm08 ABN02 (Science 295, 93) | IC fidelity + SMOKE | `8.7`: IC built from `abn02_red_fig2.csv` reproduces its `n_H(r)` to `< 0.15 dex` and `T(M)`, `f_H2(M)` to `< 1e-6 dex` (digitization + interpolation only, not a physics test); 5-step smoke test with `rel_imbalance < 1e-8`. The distance to `abn02_final_fig2.csv` is **only logged** (the run does not reach the final epoch); no validation against the final curves is claimed. `test_phase4.jl : 3`: nz=24 vs 36 smoke/convergence checks. |

## Core benchmarks

| Benchmark | Class | Asserted (file : testset) |
|---|---|---|
| Sod (Toro exact Riemann) | PUB | `test_benchmarks_100z.jl : 8.1`: L1(ρ), L1(p) `< 0.03`; energy drift `< 1e-11` |
| Noh (spherical) | PUB | `8.2`: shock radius within `5 %` of `|u0|t/3`; post-shock mean ρ/(64ρ0) and T/T_RH within `10 %` |
| s5_zams15 `fb_eps → 0` | INT | `test_section4_5_gates.jl : 3`: `Tc` rtol `5e-4` (1e-6), `1e-4` (1e-8) vs `fb_eps = 0`; `R` rtol `1e-4`, `1e-5` |
| Thermo / Jacobian consistency | INT | `test_section4_5_gates.jl : 1`: `_zone_conv_thermo` vs `eos_lte_nuc` rtol `1e-10…1e-13`; `nkcheck max_rel_err < 1e-6`, AD repeat error `== 0.0` |
| TR-BDF2 / `:tov_1pn` energy ledger | INT | `test_section4_5_gates.jl : 4`: `rel_imbalance < 1e-7` |
| Restart | INT | `test_section4_5_gates.jl : 5`: 20-step restart bit-identical (`isequal`) |
| Trace-weight / EOS hygiene | INT | `test_section3_hygiene.jl`: see file; not summarized here (no claim of `3.2e-13`-type numbers is made) |
