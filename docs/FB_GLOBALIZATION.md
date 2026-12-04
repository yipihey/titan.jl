# Newton globalization at the exact Fischer–Burmeister TDC row (Titan.jl v2-prod 3ec8b7f)

Scratch: `/zpool/nvme/data/tabel_scratch/titan_popiii/v2prod/fbglob/` (logs, scripts, trees named below).
Patch: `fbglob.patch` (against 3ec8b7f; applies unchanged to v2-prod-av 730c9e4).

## 1. What makes the line search fail

Instrument: `diag_newton.jl` (verbatim copy of `newton_solve!` plus, per iteration: exact slope of the merit
along `d` from one ForwardDiff `J·d`, FD slope of the merit along the line-search path (apply_update + new scales)
and in δ coordinates, merit-norm linear residual of the GMRES step, top rows of the merit change, w/F per node).
`F_tdc` read from a Float64 stash in the diagnostic trees (`base`, `treeav`).

Merit actually used: `M(x) = ‖W D⁻¹ R(x)‖₂`, `D_r = max_c |J_b[r,c]|` and trace weights `W` frozen per
linearization; Armijo `M(α) ≤ (1 − 1e-4 α) M0`, α = 1, 1/2, …, 12 trials (α_min = 2.44e-4).

### Case A (test_section4_5_gates test 3, cold start, dt = 100 s, av_coeff = 0)  — log `A_diag_av0.log`
| check | result |
|---|---|
| descent | AD slope dlnM/dα = −1.0000 at every iteration; FD slope on the line-search path −1.0000 for α ≤ 1e-3 |
| GMRES tolerance | merit-norm linear residual 7.4e-9 (Ruiz-norm 7e-16): exact Newton direction |
| posmap | w is updated linearly; M along apply_update path = M in δ coordinates to 6 digits |
| subdifferential element | node 17 is NOT at the corner: w17 = 0, F17 = +1.76 cm/s at it 10 → φ differentiable, element (1,0) unique |
| row scaling of the w row | **deciding**: row 17 scale = s_w17 = w_floor·c_s = 1.48e4 cm/s, while max_c|∂F17/∂δ_c| = 1.09e8 (ratio 7.4e3, `probeS.log`) |
| merit | C¹, but the full step adds +4.85e4·M0² from row 17 alone (linear prediction 0); M(1)/M0 = 220 |

Mechanism: on the active branch (w = 0 < F) the generalized-Jacobian element is (1,0), so the Newton step keeps
w17 = 0 and moves F17 to the value the rest of the system wants, ≈ −5.0e3 cm/s.  Past α* = F17/|ΔF17|
(≈ 3.5e-4 at it 10) the row becomes φ = 2F and the merit, which measures it in units of s_w17 = 1.5e4 cm/s, grows like
4.85e4 (α − α*)² M0²; Armijo then needs α ≲ α* + O(1e-4).  Each accepted step pushes F17 closer to 0⁺, so α*
shrinks (accepted α: 0.5 1 0.5 0.5 0.25 0.031 0.016 0.0078 0.0039, then < 2.4e-4 → fail).  Zeno-type stall at the
kink (w17, F17) → (0, 0⁺), trueres 6.66e-4 at (z3, eq5).

### Case B (v2-prod-av 730c9e4, replay from exc_state_0000059, step 61 stage 2, dt = 2.082e9 s, θ = 1) — `B2_diag.log`, `anaB.log`
| check | result |
|---|---|
| descent | AD slope −1.0000; FD slope −0.98 at α = 1e-6, +0.69 at α = 1e-4 (curvature, not a wrong derivative) |
| GMRES tolerance | not causal at the stall: 2 GMRES its, merit-norm linear residual 0.010; identical to the band-Newton direction. (At it 5 the Ruiz-norm tolerance 1e-3 left a merit-norm linear residual of 1.18, i.e. no descent guarantee, but the slope was still −0.96.) A variant with GMRES left-scaled by the merit weights (tree `treeM`) stalls identically |
| preconditioner at w = 0 | no: band-Newton and GMRES directions agree to 3 digits |
| subdifferential element | smooth point: w20 = 2.81 cm/s, F20 = 0.026 cm/s, ∂φ/∂(w,F) = (4.3e-5, 0.991) |
| row scaling | no: row 20 scale 544 ≈ |∇F20| on this branch; the FB-row scale fix alone (tree `treeavS`) stalls identically |
| posmap | no (w linear; M along path = M in δ coordinates) |
| merit | **deciding**: 98 % of M² is the node-20 FB row; the exact Newton step has |δ|∞ = 5.6 (dw20 = +91 cm/s with w20 = 2.8) along a nearly singular coupled direction (w20 with T19, T20, …).  M along d: 1942 (α=1), 117 (0.1), 2.66 (1e-2), 1.016 (1e-3), 1.00007 (1e-4), 0.99999 (1e-5): Armijo needs α ≲ 1e-5 < 2.44e-4 |
| stationary? | no: the Cauchy step along −J_bᵀW²D⁻²R (exact slope −5.005e-9 = −‖g‖² to 6e-5) predicts M/M0 = 0.463 and gives 0.461 |

Holding everything but w20 fixed, F20(w20) is monotone with slope ≈ 0.6 through a root at w20 ≈ 2.77 (`B2_scan2.log`);
the near-singularity is in the coupled system, not in the FB row.  Every line-search failure in the replay is on this kind
of row (nodes 14–20), consistent with the previous review.

So: A is the merit's row scale of an FB row on the active branch; B is a line search restricted to a Newton direction
that is exact but huge (near-singular J).  Neither is a wrong Jacobian element, posmap, or GMRES.

## 2. Case A: spurious stationary point or globalization failure?
Globalization failure; the complementarity problem has one solution here (`A2_av0.log`, `A2_av05.log`):
* restricted problem (row 17 replaced by w17 = 0, solved from the stalled iterate, 4 its, trueres 1e-14): F17 = −5055 cm/s
  < 0, i.e. the w17 = 0 branch is infeasible (φ17 = −1.0e4);
* the stalled iterate is not stationary for Ψ = ½M²: J is nonsingular and the slope along d is −M0² (exact);
* eps = 1e-10 → exact-FB reference: w17 = 5024.2 cm/s, F17 = −4e-8; av_coeff = 0 and 0.5 land on the same active set
  (nodes 2–17) — the av = 0.5 run passes only because a large step happened to be accepted at it 9–10.

## 3. Fix (patch `fbglob.patch`)
Same residual equations, same Jacobian elements (exact AD everywhere it is differentiable), same convergence test
(`trueres` still uses `row_jmax`), no new config, no clamp/floor/gate/smoothing/continuation; one solve path.

**(S) FB-row merit scale.**  For the w row of node j the frozen merit scale is
`D_r = max( max_c |∂φ_j/∂δ_c| , max_c |∂F_j/∂δ_c| )` (all other rows: `max_c |J_b[r,c]|` as before).
`max_c |∂F_j/∂δ_c|` is recorded during the existing colored band assembly (residual! returns the Dual `F_tdc` through a
new keyword `tdc_F_out`; ~nb Duals per pass).  Reason: every element of the Clarke generalized Jacobian of
φ(w,F) is (1−a)∇w + (1−b)∇F with a²+b² ≤ 1, so the row's natural scale is that of both arguments; the current element
(1,0) on the active branch hides ∇F and measures a kink crossing (φ = 2F) in units of w_floor c_s.  The scale is frozen per
linearization, so M stays a fixed weighted norm, Ψ = ½M² is C¹, and an exact Newton step still has slope −M0.
Off the active branch (w > 0, F ≈ 0) the element is ≈ (0,1)·∇F, so D_r is unchanged up to the factor max(1,·).

**(C) Cauchy step when Newton backtracking is exhausted.**  If the 12 Newton trials fail (where the old code returned
failure):
1. `g = −J_bᵀ (W² D⁻² R)` from the assembled band (exact except the frozen non-local couplings; cost ≈ 25·neqn²·nb flops,
   i.e. negligible — an exact reverse product Jᵀv is not available: ForwardDiff only, and n forward passes, n = 4343 in
   ABN02, are prohibitive);
2. one ForwardDiff pass `J g` (the same cost as one GMRES iteration); exact slope `s = (W D⁻¹ R)·(W D⁻¹ J g)`,
   curvature `c = ‖W D⁻¹ J g‖²`; taken only if `s < 0` (descent verified with the exact J, not assumed);
3. Cauchy length `t_c = −s/c` (minimizer of the Gauss–Newton model along g), step `d_c = t_c g`;
4. Armijo on Ψ: `Ψ(x ⊕ α d_c) ≤ Ψ(x) + 1e-4 α t_c s`, α = 1, 1/2, … (12 trials, same admissibility checks);
5. if that fails too, the solve fails exactly as before.

Relation to the literature.  This is the classical "Newton direction, else gradient of the merit, Armijo on ½‖Φ‖²"
pattern of semismooth-Newton globalizations for FB systems (De Luca–Facchinei–Kanzow type; I could not verify that
reference on NASA ADS/SciX, so it is not cited).  Their switch is an a-priori test ∇Ψᵀd ≤ −ρ‖d‖^p with a
scale-dependent ρ: here it would keep the Newton direction in A for any ρ ≲ 1e-3 (and then need α ≈ 4e-5 per
iteration) and drop it in B only for ρ ≳ 6e-11 — the outcome hinges on the constant.  Exhaustion of the existing
12-trial budget is the switch used here instead, with no new constant.  The inexact-Newton descent condition
(‖R + J d‖ ≤ η‖R‖ in the merit norm, Dembo, Eisenstat & Steihaug 1982, SIAM J. Numer. Anal. 19, 400,
1982SJNA...19..400D) is satisfied by the Newton step in both cases.

Rejected candidates (measured):
| variant | A av=0 | A av=0.5 | B step 61 |
|---|---|---|---|
| v2-prod (3ec8b7f) | stall, it 10, r 6.7e-4 | 15 its | stage-2 stall → be_fallback |
| W: one relaxed (watchdog) full step | stall (19 its) | 23 its | stall → be_fallback |
| M: GMRES minimizes the merit norm | 12 its | **stall** (r 8.1e-4) | stall → be_fallback |
| S only | 9 its | 9 its | stall → be_fallback |
| C only (Cauchy fallback, old scale) | 19 its (one Cauchy step at it 10) | 15 its | – |
| **S + C (patch)** | **9 its** | **9 its** | **stage 2 converges (5 Cauchy steps), trbdf2 accepted** |
A nonmonotone (Grippo–Lampariello–Lucidi 1986, SIAM J. Numer. Anal. 23, 707, 1986SJNA...23..707G) acceptance was
not prototyped: the full steps raise M by ×220 (A) and ×1942 (B), far beyond any max-of-last-m reference, and the
one-step watchdog (W), which is strictly more permissive for one step, already fails.

## 4. Why the discrete solution is unchanged
The residual `R`, every Jacobian element used (AD of the same `residual!`), the scaled-max convergence test (`trueres`
with `row_jmax`, tolerance max(10 tol, 1e-8)) and `apply_update!` are untouched; only which trial point is accepted
changes (a different merit weight on FB rows, and a gradient step where the old solver gave up).  Any converged iterate
satisfies the same test of the same equations.  Measured:

| case | result |
|---|---|
| A, av = 0 (stalled before) | 9 its, converged; vs eps=1e-10→exact reference: max|ΔT/T| 4.2e-15, |Δρ/ρ| 6.3e-15, |Δr/r| 2.2e-15, |ΔE/E| 1.7e-14, max|Δw| 5.8e-8 cm/s (w_max 2.95e5) |
| A, av = 0.5 (default) | 9 its (15 before); vs reference: |ΔT/T| 2.9e-15, |Δρ/ρ| 8.6e-15, |ΔE/E| 1.1e-14, |Δw| 2.1e-8 cm/s |
| B, step 61 (730c9e4 + patch) | stage 1: 7 its all α=1 (before: 7 its with α=0.25,0.25); stage 2: it 1–5 Newton, it 6–10 Cauchy (trueres 4.8e-5 → 8.8e-6 ≤ 10 tol), converged; error estimate 1.106 → one dt retry; step accepted **trbdf2** at dt = 4.438e9 (before: be_fallback, dt = 7.11e9) |
| ABN02 IC + 2 steps (D1(i) config, 100 zones) | 10 + 9 = 19 Newton its, all α = 1, identical to v2-prod; final state (T, ρ, r, w, E_g, x_chem) bit-identical |

## 5. Tests on the prototype (`final/` = 3ec8b7f + fbglob.patch; node 12, 2 threads)
* `test/test_section4_5_gates.jl`: **156/156 pass** (11 m 57 s), including the new av_coeff = 0 cold-start check
  (9 its, trueres 1.3e-14, w17 = 5024.2) and `rc0.niters <= 12` (measured 9). Log `test_sec45_final.log`.
* `test/test_production_gates.jl` (D1–D4): **171/171 pass** (22 m 39 s); D3 niters 5/5/5. Log `test_prod_final.log`.
* No failures.  Case B was run on `treeavSC` = 730c9e4 + the same logic with a trace hook (`B_SC.log`); the clean patch
  differs from it only in comments and the removed trace line.

## 6. Unresolved
* B's stage 2 converges by Cauchy steps (linear rate, 4.8e-5 → 8.8e-6 in 5 steps) and stops at the loose end of the
  existing test (10 tol).  A trust-region (dogleg) combination of the Newton and Cauchy steps would converge faster on
  such near-singular directions; not done (larger change, needs the band transpose in the inner loop).
* The near-singular coupled (w20, T19, T20) direction in B is physical conditioning at dt ≈ 2e9 s (not analysed further).
* The Cauchy gradient uses J_b (non-local couplings frozen); descent is checked with the exact J, and was exact to 6e-5
  in B, but a state where the frozen couplings dominate would fall back to failure, as before.
