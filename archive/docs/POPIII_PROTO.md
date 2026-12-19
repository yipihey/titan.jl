# Pop III prototype, Stage 1 (branch popiii-proto, 24 Nov 2026)

## What is merged
subconv-mg 1f9d063 (M1-M6 convection diagnostics, MLTBUOY, TDC), tdc-henyey 9026276 (M7), mgprod 063452c (multigroup, a1a2ff4 true-residual convergence + exact J.v, hydrogen logit 54814fc, eddfac/outer-boundary g fixes), prodpkg cc7b8dc (TitanStack image, PopIIIRun.jl + popiii_run_body.jl), gasheat be26fad (docs 31, julia/photoheat_check.jl).
The cc7b8dc merge moved popiii_m2c.jl into PopIIIRun.jl/popiii_run_body.jl; our 15 hunks (CONVDIAG, MLTBUOY, TDC, ETOTLOG, LRESPTEST, MG radsolve, xn arguments) were ported by patch; CONVDIAG and TDC are typed globals set by the body.

## Stage-1 configuration
Defaults of julia/popiii_stack.jl = zie1/zie3 grey production: their run.env (later duplicate keys win: IC=abn02red, SUBZONE=0, PSWITCH=1e30, CDYN=3e5, ECHEMSPLIT=0, CONV=0.01, NLTE=ali) + NKRYLOV=1, TITAN_NOLIB=1, TITAN_MGR=600; the stack's own TCMB=54.5, CLOSJ=1, GEQRAMP, PRINTEVERY=100 also applied in production (meta files). Changed vs the old stack: CONV 1e-3 -> 0.01, DTERR 0.1 -> 0.03, GRIDEQ 1 -> off, SUBZONE 1,2 -> 0, MATTHREADS 8 -> 16; added NKRYLOV=1, SLABFLUX=1, SLABTIE=1. zie1 and zie3 agree on all physics/solver settings (they differ only in ENVEUL/ENVCORE). Per-run files: scripts/proto/run_zie1.env, run_zie3.env (mesh, IC, MCLOUD). TIMING=1 DTDIAG=1 are launcher settings (gate_run.sh sets them). Radiation grey (MGROUPS unset), convection production MLT; TDC/MLTBUOY/CONVDIAG present, off.
28 run.env keys are read by no code (ALIGROW ALISHRINK ALIWMIN CPLBAND CPLCLAMP CPLXSTOL DTRADMAX ECHEMSPLIT EPTAB ERTAUCONV FLUXTIECORE LINECOLL LINEFRAC LINEIMP LOCALJWMIN NLOFIX NLOIMPT NLOIT NLOPACJTAU NLTE PSWDEEP REZEVERY REZJSPLIT REZONE STOLCHEM TCOOLTH ...): not in the Stage-1 defaults.

## Deletions (this stage)
- ETOTAL/ETASW/ETASWTH/ETASWTIE/ETOTGRAVGRID/ERLAB/ECOMPAT error guard in popiii_run_body.jl and in noh_test.jl, phase6_run.jl, selfgrav_energy_test.jl (dual-energy path already removed 21 Nov, e3d5fab-era; nothing else reads the keys).
- Also, each verified by reading the code path: SLH (pH is always nothing; it already errored under SL3=1, which Stage 1 sets); TIEFRAME env read (TX.TIEFRAME is set unconditionally by the ECOMPAT block).
Inventory updated (docs/POPIII_SWITCH_INVENTORY.md, last section).

## Gate (logs docs/logs/proto/stage1/; runs in /zpool/.../proto/stage1)
Reference = cc7b8dc code (the pkgstart 1ed14cf runs are the same code: `git diff 1ed14cf cc7b8dc` = switch_to_prod.sh only), include path, zie1 run.env + empty phaseB.env, 8 threads, SNAPEVERY=5, compare_snaps.jl (isequal).
1. zie1 from the IC, 40 steps, merged popiii-proto vs cc7b8dc: NOT identical (201 of 300 fields; first differing step 1: u 5e-10, m 9e-14, rho 2e-13, T 3e-13 relative; by step 2 T up to 0.13 relative in a few zones, chaotic growth). Same result before the cc7b8dc merge, and for zie3 (200 of 300).
2. 50-step grey restart from z19zie1S16 (prod_ck copy): NOT identical (219 of 300; step 63335: dt differs, u 1e-7, rho 3e-10, T 2e-10).
Cause (bisected on 1-step IC runs, same config): a1a2ff4 is bit-identical to the reference; 54814fc (hydrogen ionisation unknown = logit ln(x_H+/x_HI), merged in 9a4c8d3) is the first differing commit and the later mgprod commits do not change it. popiii-proto equals mgprod 063452c bitwise (zie1 IC, 3 snapshots, 0 differences; MGROUPS=4 restart from rp_k650, 40 steps, 8 snapshots, BIT-IDENTICAL). The logit changes the grey path (unknown, DTERR/Krylov/maxdel weights), so bit identity with cc7b8dc is not attainable on mgprod-based trees without reverting it. Our convection code (off) adds no difference.
Dropped by instruction (Tom, prune): zie3 restart, image-path (TITAN_PKG) run, NKCHECK run; the TitanStack image for this tree did build (image_build.log, 373 s) but was not exercised. zie3 IC 40-step proto log kept.

## Bit-identity vs production
The Stage-1 differences vs cc7b8dc come from mgprod 54814fc (hydrogen-ionisation logit unknown), which the multigroup session verified is an equivalent change of variable in grey (LG check, /zpool/nvme/data/tabel_scratch/titan_popiii/lg_runs): at fixed dt (SDFIXDT, 2 steps) 76856d0 vs cc7b8dc agree to round-off for CONV 1e-2...1e-8 (zie1 S16: T 1e-10-7e-10, rho ~5e-10, x_H+ <= 3e-9; IC: T <= 2e-12). The free-dt differences are the step controller (min(x_H+, x_HI) DTERR weights change the proposed dt by ~5 %; at the IC cc7b8dc fails Newton at 2.4e7 s and accepts 6e6 s, the logit tree accepts 2.4e7 s). Hence the grey bit-identity reference for gate 2 is popiii-proto itself. Tight-CONV runs need DTERR = 1e3*CONV and NKRYLOV=1,CONV,60.

## Open lag
Grey Lyman-Werner heat GASQ is lagged by one step (exact in MG); measured 7e-10 relative, unchanged.

## Deferred switch-pruning candidates (not done)
BALSPLIT (CHEMB: TitanResidFast, PopIIIMaterial, PopIIIRun, in the checkpoint lag tuple), XADV2 (alias of SL3), CPLLOCAL, THCHAIN, INTEGRATOR, LTRAN, SDLAG/SDFRZ*, STEPKX, ZEROSTEP, GEQ* (inert with GRIDEQ=off), the 28 unread run.env keys above, K5, EXCAP. Not touched: NKCHECK, DTERRDIAG, EIGDIAG/EIGSTEP, SWDIAG, HELDDUMP, CONVDIAG, TITAN_PKG/envguard, MGROUPS, TDC, MLTBUOY.

## Stage 2 (24 Nov 2026): TDC is the only convection path

### Changes
- With HOT=1 (convection on) w is always the last Newton unknown (neqn+1); TDCPAR default 1,1,1,1,0.01,1,0, Henyey losses (M7), network linear-response thermodynamics (M6). `TX.TDC_ON[]` is kept as the internal "w installed" flag (set with CONVECTION in popiii_run_body.jl:783); the env switches are gone.
- Species mixing (StarMaterial.mix!, StarMaterial.jl:~551): D = alpha_D l w from the converged TDC state (was v l/3).
- DTERR: w is a combination (like r, x_me) in `combos`/`old_from!`/`refilter*` and a weighted entry in `wnorm` (Trbdf2.jl): delta_w against rtol*max(|w|, TDC_WFLOOR c_s), the convention of u and of the Newton measure; error name "w".
- config_tdc.env = config_grey.env + CONVDIAG=1 (switch lines gone); COLDMLT removed from popiii_stack.jl and config_grey.env. envguard.jl is a source scanner (no key list): nothing to edit. pc.jl: precompile lines of `_mlt_pre!`/`convcoef` removed.

### Deletions (before-state line numbers of 700e60e)
TitanResidFast.jl: `convcoef` 405-466 and `Ctx.cv`; MLT block of `residual!` 1854-1999 (incl. MLT_HS blend, MLT_AD lagged path, MLT_BUOY branch, tau gate); `_mlt_pre!` 1211-1242; `TAU_MLT`, `MLT_AD`, `MLT_HS`, `MLT_NOINFALL`, `MLT_BUOY`, `MLT_RCAP`, `MLT_HSDISC` 896-955 (RCAP form and the discrete DlnP_hs, `lph`, are unconditional in `_tdc!`); WS fields mnad/mcp/mdl/mkp; SW_MLT* registrations (1465-1466); conv_diag_pass w_tau/w_inf/tau/cvw. PopIIIRun.jl:633-637 (TDC global :38, MLTBUOY, COLDMLT, RCAP/HSDISC settings); popiii_run_body.jl:319-320 (TDC env), TitanFortran.jl:116 (meqn now keyed on HOT=1); PopIIIMaterial.jl: `COLDMLT`, `cold_thermo` (233-247), `material_thermo(::NetGas)` with the 1e30 placeholder (309-318); CONVDIAG fields hs_w, nad_used, nab, w_tau, w_inf, tau, w_th (PopIIIRun.convdiag_snap, runrec.jl cv_* exports; fpot_th := fpot). stepdiag.jl QS_MLT_OLD line. Inventory: docs/POPIII_SWITCH_INVENTORY.md, last section.

### Gate (logs docs/logs/proto/stage2/; runs in /zpool/.../proto/stage2; cores 64-87; Stage-1 = 700e60e tree, same settings, CONVDIAG ETOTMON on)
| gate | Stage 1 (700e60e) | Stage 2 |
|---|---|---|
| T0 tdc_tests t4-t10, mesa | - | all PASS, exit 0 (9,5,3,1,3,16,2,15) |
| 1 NKCHECK grey, front S6_auto1 (AD-FD 2-norm) | 1.5e-10 (ref) | 3.0e-10; non-w rows <= 2e-8 except F_r 3e-3 (as before: noisy F_r rows); w rows: front zones 3e-16, worst w row 1.0 (zone 98, w~0 kink/noise) |
| 1 NKCHECK grey, S16 (iteration 1) | - | 2.9e-10; w worst 1.9 (zone 50) |
| 1 NKCHECK MGROUPS=4, c5_dA | 2.306e-7 (ref) | 4.1e-7 (T/E_g4 6.6e-7 zone 21; w worst 1.0; F_g2 row z101 noise) |
| 3 zie1 S16, 50 steps | 50 acc, 1 Newton rej, dt med 6.55e6 s, t_sim 1.97e8 s, F_c/F_tot 0, 629 s total wall | 50 acc, 1 Newton rej, **dt med 23 s, t_sim 894 s**, F_c/F_tot 1.0, P_t/P 0.042, w_max 4.2e7 cm/s, 2276 s wall |
| 3 zie3 S8, 50 steps | 50 acc, 0 rej, dt med 8049 s, t_sim 4.49e5 s, F_c/F_tot 0, 772 s wall | 50 acc, 0 rej, dt med 8260 s, t_sim 4.81e5 s, F_c/F_tot 0.97, P_t/P 0.012, 1249 s wall |
| 4 ETOTMON |sum imb|/sum thr, S16 / S8 | 2.1e-3 / 1.1e-3 | 6.5e-4 (max G 7e-3) / 1.2e-3 |
| 5 zie3 fp3a1 MG, 40 steps | 40 acc, 0 rej, dt med 9248 s, 1743 s wall | 40 acc, 0 rej, dt med 9312 s, ledger 3.0e-3 (same), 2716 s wall |
Wall includes ~400-700 s start-up (no TITAN_PKG image used); per-step wall not separable here.

### Findings
- Gates 5 and zie3 S8 pass (accepted, dt, ledger). Gate 1 passes on non-w rows (grey 2x the Stage-1 2-norm, MG 1.8x: both dominated by w rows where w ~ 0 or at an FB kink; w rows are exact at the front zones).
- **zie1 S16 collapses to dt ~ 10-60 s** (Stage 1: 6.5e6 s). Not caused by the w DTERR term (TDCWERR=0 run: dt median 33 s) nor by the mixing patches (bridge/tmax off: 21 s). The checkpoint has no w (starts from w = 0) and Stage 1's MLT had no convective flux at all in this state (F_c/F_tot 0) whereas TDC convects the core (F_c/F_tot ~ 1, w to 4e7 cm/s, limiting variables w / u / F_r / E_r of central zones): a restart transient or a real timescale. 50 steps cannot tell; needs a longer S16 run from a TDC state (w carried in the checkpoint).

### Open items
- zie1 S16 dt collapse above (longer run from a TDC checkpoint; carry w in checkpoint is implemented, `aux.tdc`).
- (closed in Stage 7) mix! `bridge`/`tmax`/`capmix` patches: deleted. Non-coupled network species (HD tail): mixed by `mixtail!`.
- Legacy MLT drivers break: s5_run.jl, qstar_run.jl (TX.MLT_* assignments), QuasiStarSetup/ProblemSetup/extend_grid/newtrace (CONVECTION without w), popiii_regress SUBC, stellareos_test uses only material_thermo (kept). scripts/subconv diag_*.jl, abnfig.py read removed cv_* fields.

- mix! `bridge=4`/`tmax=0.02` patches kept: switching them off changed nothing on S16 but S16 is in the transient, no test on a state with a moving core boundary (gate 3 zie3 has no hot core effect). Delete once a TDC state is tested.
- Non-coupled network species (Y of the stellar network outside the coupled x_H+, x_H2): not mixed by TDC rows, only by mix!.
- Legacy MLT drivers, popiii_regress SUBC, scripts/subconv diag_*.jl, abnfig.py: resolved in Stage 8 (below).
- No TITAN_PKG image built for this commit; NKCHECK w rows at the FB kink are not FD-testable (tol.json 'w rows info').

## Stage 2b (24 Nov 2026): the zie1 S16 dt collapse is a real overturn, not a TDC defect

Diagnosis (scripts and profiles in docs/logs/proto/stage2b/; runs in .../proto/s16diag/, d0 = 12 steps with SNAPEVERY=1, d1 = 90+ steps with SNAPEVERY=10; no julia code changed).

**The S16 start state is a convectively unstable core that Stage 1 never mixed.** In the Stage-1 snapshot (ref_r16, step 63335) zones 2-20 (r < 7e10 cm, T = 1.4e8 K, beta = 0.035) have ∇ = dlnT/dlnP = 6.0 against ∇_ad = 0.25, delta = 114, and the density RISES outward (rho 2.5 at the centre, 5 at k = 17, 30 at k = 20, constant T, radiation-dominated so P hydrostatic at any rho): an entropy-inverted core. Stage-1 MLT had no flux there (CONVDIAG sup = NaN, F_c = 0), so the star sat in it with dt 6.5e6 s. TDC (w free) correctly finds sup = 3-12 at every core interface.

Hypotheses:
- H1 hot-branch blob thermodynamics: NEGATIVE. `lr_zone` hot class = `h.gas` differentiated; `LResp.lresp_derivs` adds P_rad = aT^4/3, e_rad = aT^4/rho (same as conv_thermo, same as the residual's energy row with fedd = 1/3, E_r/aT^4 − 1 = −2e-5 uniform in the Stage-1 state). Core interfaces: Gamma1,b = 1.3389, delta_b = 113.7, c_P,b = 1.21e12 = h.thermo's frozen values (nad_fr = 0.2500, 1/Gamma1 = alpha − delta ∇_ad holds); the blob sup = 3.3-5 against ∇ − ∇_ad = 5.75 differs by the mu-gradient term of the Ledoux form, as designed. Only the blend band T1..T2 (not populated here, T > 1e8) uses h.gas without the table blend in `lr_zone`: a known inconsistency, irrelevant at S16.
- H2 ΔlnP_hs/RCAP: NEGATIVE as a cause. lph = −6.6e-7 … −3e-6 in the core (matches −rho g Δr/P to 9 %), l = 1.0e9 (= r) ≈ alpha·r by the RCAP form; ΔlnP (actual) / lph = 1.09 in the Stage-1 state. The normalisation is tiny (delta |lph| ~ 1e-4) so sup is a sensitive indicator, but it is the true density contrast Δln rho = 2.5e-4 … 2.8e-3 per zone, not noise.
- H3 real fast transient: POSITIVE. The ℓ = r, a = 3.4e3 cm/s … 1e8 cm/s (zone 2 … 20) and sup = 3-12 give growth within ~1e3 s at r > 1e10 cm; w reaches 3-4e7 cm/s (Mach 0.06), P_t/P 0.04, and the core overturns: rho_c 2.5 → 40 (monotone, uniform core by step 63420), u = ±1e8 cm/s breathing of period ~150 s (T at k = 9 swings 5 %), i.e. the sound-crossing time r/c_s = 100 s of the radiation-dominated core. dt follows this dynamics, TR-BDF2 error control on w/u/F_r at 3 %: 13 s at start, 20 s (steps 63335-63370), 117 s (63380), 323 s (63399), 1.45e3 (63409), 3.4e3 s (63419), 0.7-3e3 s afterwards. At step 63430: w 4e4 … 1.5e6 cm/s, sup 0.9 … 4e-5 (≈ MLT, w/(a zeta) ≈ 0.5 … 1), P_t/P < 1e-4, F_c/F_tot = 1 only because the core is adiabatic and carries its own energy. No Stage-2 defect: the Stage-1 "dt 6.5e6 s" was the unmixed unstable state.
- H4 w ≫ a zeta: only in the first steps (w/(a zeta) = 13 at k = 2, 4 at k = 5, 1.7 at k = 11, 0.4 at k = 20): w at the inner interfaces is fed by diffusion/advection from the violently growing outer part, not by the local source (a²sup/ℓ·dt = 0.7 cm/s in 13 s); it relaxes to a zeta on ℓ/w = 1e4 s. Not a units/limit error: U = 2.4e-4 … 1e-9 = U_KW limit at large omega (omega = kappa rho l = 0.26·2.5·1e9 = 7e8).
- SWDIAG / FB flips (coordinator): the limiting w zones (3, 5, 9, 14, 43, 51) are all deep in the w > 0 branch (w = 1e5 … 4e7 ≫ the F scale; F ≈ 0 at the solution, fb ≈ F smooth); the w ≈ 0 kink only sits at the convective boundary (zone 22-23), never the limiting zone. No switch flipping seen; the decide(:up) donor records are untouched by w ≥ 0.

Gate rows (no code change, so the Stage 2 rows above stand; HEAD cdaf476):
| gate | result |
|---|---|
| S16 50 steps | dt 13 s start, 117 s at step 45; 90 steps (d1): dt 3.4e3 s at step 85, core rho uniform 40, P_t/P 1.6e-4, w ≈ 0.5-1 × a zeta |
| NKCHECK grey S16 / zie3 S8 50 steps | unchanged (no code change; Stage 2 rows) |

Consequence for production: restart a TDC production run from a state that was evolved without convection (S16) pays ~100 steps (~1500 s sim, ~1 h wall at 8 threads) for the overturn of the entropy-inverted core; this is the physical response, not a stall. Starting TDC from the S6/S8 windows, where the hot core is stable, has no such transient (zie3 S8: dt 8e3 s).

## Stage 2c (24 Nov 2026)

### B. Why the Stage-1 (700e60e) MLT gave F_c = 0 in the S16 core: NaN optical-depth gate, a PRODUCTION BUG (not "sup = NaN")

Evaluation: `docs/logs/proto/stage2c/diagB.jl` (hook after one step of the S16 restart in a 700e60e scratch tree, production defaults COLDMLT=1e4, MLT_AD/HS/RCAP/HSDISC, MLT_NOINFALL; output `diagB.out`; Float64, 1 step, no long run). The `sup` column of CONVDIAG is NaN only because the non-BUOY path never writes `:sup` (the recorder's initial NaN); the real NaN is `cvw` (the τ gate):

- Every core interface is evaluated correctly: k = 6 … 25 (r < 1.2e11 cm) ∇ = 5.3 … 6.06, ∇_ad = 0.25 (h.thermo, identical to the value the block used), c_P = 1.2e12 … 4e9, δ = 114 … 4.3, κ = 0.263 … 0.279 (identical to a fresh `material_opac` at ZONE = k), lp_raw = lph (hs_w = sw = 1, hydrostatic), sup = ∇ − ∇_ad = 5.75 … 0.016, U = 2e-4 … 1e-10, ζ = 2.4 … 0.13, gate-free flux F_pot = 1.8e19 … 5.7e26. No NaN in h.thermo, in the blend, in κ, in the logs.
- The flux is `fconv = wτ · F_pot` and **wτ = cvw[k] = NaN for all interfaces k ≤ 25** (τ = NaN), so `wτ > 0 || continue` (TitanResidFast.jl:1868, production cc7b8dc:1557) skips the interface: fcv = 0, no MLT in the whole hot core.
- τ is the Rosseland depth integrated from the outside in (`convcoef`, :453 / production :411), first NaN at k = 25 (ρ = 22.9, T = 9.95e7), then k = 24 (ρ = 31.3, T = 1.14e8); everything inside inherits it.
- Origin of the NaN, step by step: `convcoef` computes the zone opacities χ_k for the τ integral with `ZONE[]` not set to k. The threaded pre-sweep sets `ZONE[] = z0` (TitanResidFast.jl:436, production :398), z0 = the stale `ZONE0[]` left by the last material sweep = 104 (the outermost, a network zone, cold), and the serial tail (:452, production :410) calls `material_opac(m, ρ_k, T_k)` with whatever ZONE[] is current. `material_opac(::NetGas)` then takes the NLOIT network branch (`nlo_it`, `!eqzone[z0]`) with zone 104's populations (NLOST) applied at the hot core state: for the core zones that is a nonsense value already without NaN (χ = 0.048 or 0.149 instead of 0.263 at k = 6 … 23), and NaN where n_e is large: `nlo_ratio → nlo_base` (PopIIIMaterial.jl:633, production :572) calls `G2O.n2_lte(T, n1e, nee, …)`, G2Opacity.jl:117-121 (identical in production):

      w = ntuple(n -> Z0.occupation(n, 1, Nion, Nneu), NLEV)
      U = sum(n^2 * exp(…) * w[n] / w[1] for n in 1:NLEV);  nH0 * 4 * exp(…) * w[2] / w[1] / U

  `Z0.occupation = exp(ln_occupation)`, ln w_1 = −(4π/3)·16·N_ion·q³ with q = e²/χ_1: it underflows to exactly 0 for **N_ion = n_e > 9.4e24 cm⁻³** (ln w_1 < −745), i.e. fully ionised gas of ρ ≳ 20 g cm⁻³; then w[1] = 0, `w[2]/w[1] = 0/0 = NaN` (U and the result). Checked: ln w_1 = −1152 (ρ = 31.3, n_e = 1.4e25), −797 (ρ = 22.9), −274 (ρ = 7.45, fine). `nlo_base` is NaN at (31.32, any T) and finite for ρ ≤ 20 at T = 1.14e8. `means_fast` already uses `ln_occupation` differences for exactly this reason (G2Opacity.jl:225, 238); `n2_lte` was not converted.
- Condition: a hot zone with n_e > 9.4e24 cm⁻³ (ρ ≳ 20, T above NLOITW) inside the τ integral. In the S16 state zones 20 and 21 (ρ = 31.3, 22.9) trigger it, and NaN propagates to the centre. zie3 S8 (ρ_max 0.48, hot zones ρ < 0.5): τ finite everywhere, not affected.
- Production impact: `prodpkg` cc7b8dc has the same `convcoef` τ loop (:398/:410), the same `nlo_base` call (:572) and a byte-identical G2Opacity.jl (`git diff 700e60e cc7b8dc -- julia/G2Opacity.jl` empty; 700e60e only adds CONVDIAG recording to convcoef). So **zie1 (S16 and any state with a ρ > 20 hot zone) runs with NO convective flux in its core: the entropy-inverted core stays unmixed, and the dt of ~6.5e6 s is that unmixed state (Stage 2b)**; any production run whose hot core reaches ρ ≳ 20 g cm⁻³ is affected, zie3 only if it gets there. TDC (Stage 2, HEAD) has no τ gate and no `convcoef` (not affected by this line).
- Proposed fixes (not applied; production is not touched): (1) `n2_lte`: `lw = ntuple(n -> Z0.ln_occupation(n,1,Nion,Nneu), NLEV)`, `w[n]/w[1] = exp(lw[n]-lw[1])`; (2) `convcoef`: set `ZONE[] = k` (the zone's own) before each χ_k, in the pre-sweep task and in the serial loop; the table zones then take `OPAC[]` (0.263) and the τ values become right.

### A. Long TDC run from S16 (HEAD 6241f5a code, image popiii-proto-6241f5a, cores 64-71, 8 threads)

Run: `scripts/proto/stage2c_runA.sh` (250-step segments, CKEVERY 50, SAVE tdcA, SNAPEVERY 10, CONVDIAG, ETOTMON), outputs `.../proto/stage2c/A/`; record `docs/logs/proto/stage2c/A_table.tsv` (175 snapshots, one per 10 steps: dt, rho_c, T_c, w_max/zone, P_t/P max, F_c/F_tot core, u_core_max, r_cb, t_sound, l/w, sub-shock layer, ETOT; table script `scripts/proto/stage2c_table.jl`) and `A_fine.txt` (40 steps, SNAPEVERY=1, run by `stage2c_fine.sh`). Stopped by hand at the segment end of step 65084 (1750 steps of the 2000 cap; 4.4 h wall; "steady" criterion never met, dt still falling slowly, see below).

dt trajectory (median per 100 steps, t_sim since start): 63334-63440 dt 16 s -> 3.4e3 s (t 5e4 s), the overturn of Stage 2b (rho_c 2.2 -> 40, w_max 4e7 -> 1.5e6); 63440-63840 (t 5e4-1.1e5 s) dt 8-300 s, median 30-100 s; 63940 median 5.9e3 s (max 3.9e4 s; t 1.1e6 s, the one interval where the front stalls); 64040-65084 (t 1.75e6 -> 2.0e6 s) median 2.4e3, 630, 356, 326, 319, 255, 217, 229, 176, 172, 166 s, i.e. falling slowly towards ~1.5e2 s. **dt does NOT return towards the Stage-1 6.5e6 s** (factor 4e4 below).

What limits dt: not the core. After the overturn the core is quiescent: u_core,max 1e8 cm/s (start) -> 4e3 (step 63340+100) -> 0.1-1 cm/s from step 63940 (Mach 1e-9; A_fine: u 0.13 -> 0.6 cm/s over 5e3 s, a slow secular drift, no oscillation; T_c, rho_c constant to 1e-8), w_max 6.2e4 cm/s, P_t/P 1e-7, F_c/F_tot 0.47-1 in the core (0.47 at the convective boundary interface, 1 inside), no sub-shock unstable layer (layer_n 0). Core breathing: the 150 s breathing of Stage 2b is gone within ~100 steps (u 1e8 -> 6e6 by t = 640 s, 3e4 cm/s by t = 3.5e4 s), amplitude is far below any dt effect; no period left to measure. Time scales (core r_cb = 8.99e10 cm, c_s = 1.77e8 cm/s): sound crossing r_cb/c_s = 509 s (innermost zone dr/c_s ~ 4 s); convective turnover l/w = 1.0e6 s (l = 6e10, w = 6e4) at the end, 7e3 s right after the overturn (w 1e6); both are not limiting (dt 1.7e2 s). The limiting variable of the DTERR controller over the 1750 steps (counts): T 695, z_H 920, w 101, F_r 85, u 32, others ~0: it is **T and z_H (hydrogen ionisation) of envelope zones 51 -> 56**, a heating/ionisation front moving outward, 1 zone per ~1.5e4-5e4 s (zone 51 at t 6e4 s, 52 at 7.5e4, 53 at 9e4 ... 54 at 1.9e6), driven by the luminosity increase after the core mixed (F_r at zone 50: 5.8e10 -> 3.1e12 erg/cm2/s, T[50] 6.6e3 -> 1.3e4 K in 7e4 s). dt follows the thermal/ionisation time of the zone the front is in (a sawtooth of 65 -> 270 s, growth factor 1.3 per step then reset, is the step controller on that zone). It will rise again when the front has crossed the envelope zones (dt jumped to 3.9e4 s during one stalled interval at step 64020). So the answer to the question: a physical process of the envelope, neither core breathing nor convective turnover; reaching a dt comparable to Stage 1 needs the envelope to settle (many 1e6 s of simulated time, beyond the 2000 steps).

Counters (cumulative since S16): Newton failures 17468 -> 17702 (234 in 1750 steps, 13 %); error-control rejections 250 -> 251 (1). ETOTMON (per 10 steps): |sum G| median 2-5e-3, max|G| <= 1.4e-2 of the stage throughput in the first 950 steps (later lines carry no ETOT text: the ledger prints only at Newton-solve counts that are logged; see A_table columns etot_*, NaN = no text).

Checkpoint: `/zpool/nvme/data/tabel_scratch/titan_popiii/cklib/zie1/S16_tdc/m2c_z19zie1S16_tdc.{aux,tstate.gz}` (step 65084, t_sim 2.0e6 s after S16; w carried in aux.tdc; env files run_zie1.env, run.env there; README line appended). Use `CKSRC=cklib/zie1/S16_tdc RESTART=z19zie1S16_tdc` as the TDC gate-3 state: it starts with dt ~100-300 s (envelope front), core relaxed, so gate-3 on it measures the envelope front, not the S16 transient.

## Stage 2d: n2_lte fix and stale-ZONE audit (24 Nov 2026, branch g2fix from 5f88312)

### n2_lte / occupation-probability quotients (fix of Stage 2c B)
`Z0.occupation = exp(ln_occupation)` underflows to 0 for N_ion > 9.4e24 cm⁻³, so every quotient `w_n/w_1` formed from `exp(ln w)` is 0/0 = NaN. All quotients are now `exp(ln w_n − ln w_m)` (generic in the number type; ForwardDiff Duals pass, derivatives exact):
- `julia/G2Opacity.jl` `n2_lte` (L117-123): partition sum and `w_2/w_1` from ln differences. Where level 2 is wholly dissolved the result is a correct 0 (exp(−1e3) underflows, no NaN).
- `means` (slow reference): `pH0` (L64, w_n/w_2), `UHe`/`pHe` (L67-68, He II w_n/w_1; the clamp `max(UHe,1e-300)` is no longer needed, UHe ≥ 1), dissolved-level factor `d` (L87, w(n*)/w_n).
- `means_fast` (L225-233): `pH[n]` (w_n/w_2) and `pHe[n]` (He II w_n/w_1, normalised by UHe) from ln differences (the `d` of the DIS loop was already a ln difference); `mws.wH/wHe` are still stored (unused).
- `group_fast` (L359-366): same `pH`, `pHe`. (Its `d` at L371 was already a ln difference.)
- `julia/z0/opacity.jl` `level_pops` (Z0Physics): `occupation(n)/w1H`, `/w1He` as ln differences (was 0/0 for n_e > 9.4e24). The other `occupation(...)/max(s.wH[n],1e-300)` sites there (L145, L158, L191, L220) already clamp the denominator: no NaN (r → 0 or d → 1 for flushed levels), left unchanged.
- PopIIIMaterial.jl has no occupation quotient (only calls `G2O.n2_lte`, `nlte_means_fast`); ChemNet.jl HM88 `w_n` is its own code (not changed).
Test: `julia/tdc_tests/t12_n2lte.jl` (log `docs/logs/proto/stage2d/t12_n2lte.log`, exit code 1 on FAIL): finite on n_e 1e10…1e27 × T 1e4…1e9 × 3 neutral regimes (1155 states, old formula NaN/0 in 264 of them); vs a 300-bit BigFloat evaluation of the old formula ≤ 1e-13 relative (worst 9.9e-14, the generic rounding of exp(−|ln w|) with |ln w| ~ 1e3; the old double formula agrees with the new at ≤ 5.5e-14 where it is finite, so the 1e-14 target is not reachable in double for n_e ≳ 1e23, and is met elsewhere); ForwardDiff vs central FD ≤ 1e-5; means/means_fast/group_fast finite incl. Dual derivatives at n_e up to 1e27.

### Bit-identity (40 steps zie1 from the IC, proto config, `scripts/proto/gate_run.sh`, 8 threads, SNAPEVERY=5; old = 5f88312, new = this change)
BIT-IDENTICAL: 10 snapshots, 300 fields, 0 differences (`scripts/proto/cmp_snaps.jl`). The IC run has no zone with n_e > 9.4e24, and in its (cold, low-density) zones ln w_n − ln w_1 is ~1e-10 or smaller; the reformulation caused no round-off difference in any stored field (the change is a reformulation: exp(lnw_2−lnw_1) vs exp(lnw_2)/exp(lnw_1) differ by ≤ 5.5e-14 relative where both are finite, and not at all here). Outputs: `/zpool/nvme/data/tabel_scratch/titan_popiii/proto/stage2d/out/{old,new}`.

### State of the diagB core with the fix (S16 restart, 1 step, `docs/logs/proto/stage2d/diagC.jl`, evaluate only)
Hook = first timestep of the S16 restart (z19zie1S16, scratch copy of this tree with the LRESPTEST hook moved to a DT hook, because the Krylov path never calls `matgen`; the julia/ code compared is this commit's). Output `docs/logs/proto/stage2d/diagC.out`. All 100 zone opacities (outside in, ZONE[] = k) are finite and positive, χ = 0.254 … 0.335 cm² g⁻¹ (electron-scattering/Kramers range, 0.2543 in the core), τ(centre) = 1.267e12, 0 non-finite zones (Stage 2c B: NaN from k = 25 inward). `nlo_base` at (ρ, T) = (31.32, 1.142e8), (7.451, 1.385e8), (22.9, 9.95e7), n_e = 1.4e25, 3.4e24, 1.1e25: finite (23.73/11.02, 228.0/5.59, 23.66/11.20); `n2_lte` = 0 there (H n = 2 completely dissolved at this density: ln(w_2/w_1) < −745, the correct value, not NaN); `nlo_base` NaN scans over ρ (2…31.3 at T 1.142e8) and T (1e6…1.4e8 at ρ 31.32): no NaN. (The state of this restart is the S16 state after the setup, core ρ = 57.7, not the post-step diagB state with ρ_c = 28.)

### Audit: readers of `TX.ZONE[]` (ZONE0 / task-local cell) outside the loop that sets it
`ZONE[]` is read by `material_gas/opac/source` of NetGas (PopIIIMaterial.jl:110 PrimordialGas, :203 `material_gas0`, :231 `material_source`, :908/:923/:933 `material_opac`/`material_opacg!`), StarMaterial.jl:114/142/169, StellarMaterial.jl:35. Callers of those functions in this tree (HEAD):
| caller | ZONE set for k? | risk |
|---|---|---|
| TitanResidFast.jl:1042 `_matzone!` → material_gas/gasne/source/opac(g) at :1044-1051 | `ZONE[] = k` first | none |
| TitanResidFast.jl:811 `source_old!` (material_source) | `zone_sweep!` sets ZONE[]=k (task-local on threads) | none |
| TitanResidFast.jl:1067-1069 `_buoy_zone` (material_lrzone, explicit j) | `ZONE[] = j` | none; leaves ZONE0 = j (stale for later readers, none read it unset) |
| TitanResidFast.jl:1425 CPL_ZONE sweep | inside `zone_sweep!`, ZONE0 restored after | none (cpl_zone takes k explicitly, does not read ZONE) |
| TitanResidFast.jl:2465 `closure_lift` material_opac | inside `zone_sweep!(a:b)` | none |
| PopIIIMaterial.jl:1341 `lift`-opacity (chiD) material_opac | inside `zone_sweep!(a:b)` | none |
| PopIIIMaterial.jl:121 `fill_eos!(PrimordialGas)` | `TX.ZONE[] = k` | none |
| PopIIIMaterial.jl:299 `fill_eos!(NetGas)`, :953 `fill_opac!`, MGOpac.jl:193 `mg_fill!` | `zone_sweep!` (serial NLOITDIAG variant sets ZONE[]=k explicitly) | none |
| PopIIIMaterial.jl:2349-2350 serial `cpl_zone` loop after the prefetch sweep | ZONE0 restored to the stale z0, but `cpl_zone`/`cpl_g` take k as argument and never read ZONE (grep: no ZONE reads in cpl_*, lr_*, conv_thermo) | none; on a cache miss the value is computed from k, not ZONE |
| PopIIIMaterial.jl:262 `conv_thermo` (explicit k, `h.thermo(ρ,T,k)`), :2310 `lr_zone` | explicit k | none |
| PopIIIRun.jl:992 TABAUD4 diagnostic | `ZONE[] = k` | none |
| TitanMaterials.jl:74/85, StellarMaterial.jl:64-76, StarMaterial.jl:178-190 (Z0Gas/stellar fill loops) | `ZONE[] = k` | none |
| s4_star.jl:92 (`Lprofile`, test script) | `ZONE[] = 1` for every interface j | low: uses zone 1's composition for all interfaces (fine for the uniform-composition test star) |
| docs/logs/proto/stage2c/diagB.jl | sets ZONE explicitly, prints both | diagnostic |
STALE callers found in HEAD: none live. The only stale-ZONE reader (convcoef's τ pre-sweep and serial tail, `ZONE[] = z0` from the last sweep) was in the old MLT path that Stage 2 removed; its vestiges remain unused: `TX.opac_pure` (TitanResidFast.jl:792, PopIIIMaterial.jl:905) and `TX.OPAC_NOCACHE` (TitanResidFast.jl:402, read at PopIIIMaterial.jl:766, never set true now). Production cc7b8dc/prodpkg still has the convcoef bug (not touched here). Residual hazard to keep in mind: `ZONE[]` after any `zone_sweep!` is the last zone of the serial order (or restored z0 by the callers listed above), so a NEW call of a ZONE-dependent material function outside a sweep must set `ZONE[] = k` first.

## Stage 3: bezier merge (25 Nov 2026)

Merge 213c78f = bezier 75305b2 (monotone Bézier formal-solution source; f/g guards and EDD_POSITIVE clamps deleted; docs/POPIII_MULTIGROUP.md §34) onto bd54a03 (Stage 2 + n2_lte fix). A deliberate physics change, gated like Stage 2 against bd54a03 (reference runs re-done, same box/nodes, `git archive` trees, images tree-213c78f[-mg] and tree-bd54a03[-mg]; nodes 13-15, cores 104-127). Logs: docs/logs/proto/stage3/ (`run_stage3.sh` driver, `m.sh` metrics, `*.metrics.txt`, `*.nkcheck.txt`, `*.dterr.txt`, ETOT logs, MG `perf.csv`); runs in .../proto/stage3/. No julia code changed.

States: zie1 gate 3 uses the TDC-relaxed S16 (cklib/zie1/S16_tdc, z19zie1S16_tdc, step 65084), pre and post alike (so no core-overturn transient; the dt ~1e2 s limiter is the envelope front); zie3 S8 (32000); NKCHECK grey on S6_auto1, MG on c5_dA; MG window zie3 fp3a1.

| gate | pre (bd54a03) | post (213c78f) |
|---|---|---|
| 1 NKCHECK=2 grey S6_auto1, 2-norm rel (eps x1) | 3.054e-10 | 2.972e-10 |
| 1 NKCHECK=2 MGROUPS=4 c5_dA | 4.118e-07 | 4.118e-07 (worst row 1.04 vs 8.28: w-near-0 rows) |
| 3 zie1 S16_tdc, 50 steps (accepted / err rej / Newton failures in window) | 50 / 0 / ~7 | 50 / 0 / ~8 |
| 3 S16_tdc: dt median, t_sim | 104.5 s, 5.06e3 s | 146.7 s, 5.82e3 s |
| 3 S16_tdc: F_c/F_tot, P_t/P (max) | 0.836, 1.416e-3 (22 steps only, see below) | 0.836, 1.416e-3 |
| 3 zie3 S8, 50 steps (acc / err rej / Newton fail) | 50 / 0 / ~4 | 50 / 0 / ~4 |
| 3 S8: dt median, t_sim | 8.26e3 s, 4.81e5 s | 5.22e5 s, 2.55e7 s (63x) |
| 3 S8: F_c/F_tot, P_t/P (max) | 0.974, 1.18e-2 | 0.999, 8.8e-2 |
| 4 ETOTMON imb/thr S16_tdc | 2.89e-3 | 3.19e-3 (+10.6 %, > the 1.05x rule) |
| 4 ETOTMON imb/thr S8 | 1.18e-3 | 5.64e-4 |
| 5 zie3 fp3a1 MG, 40 steps: accepted, dt median, t_sim, fail_tr | 39 intervals (40 steps), 9.76e3 s, 3.79e5 s, 1 | 39 intervals (40 steps), 8.75e4 s, 5.30e6 s, 5 |
| walls (S16 / S8 / MG, s) | 759 / 1148 / 2752 | 758 / 1437 / 2735 |

Findings and flags.
- Gate 1 (both) equal to pre-merge; grey -3 %, MG identical to 4 digits.
- Gate 3: all runs complete 50 steps, no step rejections by error, Newton failure counts as before; dt larger in all three windows (S16_tdc 1.4x, S8 63x, MG 9x), the expected Bézier effect (§34.2: 70x and 11x). S8 F_c/F_tot 0.999 and P_t/P 8.8e-2 are 7x the pre-merge value because the 63x larger dt covers 53x more simulated time (the windows are not the same physical interval).
- Gate 4 S16_tdc: +10.6 % over the pre-merge ledger, outside the 1.05x rule; window covers 15 % more sim time, 100 stages in both, max G 4.92e-3 vs 4.45e-3. S8 improved 2x. Not investigated further.
- Pre-merge defect seen: bd54a03 with CONVDIAG=1 on S16_tdc stops at step 65103 with `DomainError: sqrt of -1.49e-13` (run s16c, state restored to the last accepted step); 213c78f completes all 50 steps with the same settings. The F_c/F_tot and P_t/P rows of S16_tdc pre-merge are therefore from the first 22 steps (they agree with post to 4 digits). The runs without CONVDIAG (s16) are complete in both; dt/ETOT rows above are from those.
- Gate 5 with the TitanStack images (tree-*-mg, zie3 fp3a1 MGROUPS=4) did NOT finish for either commit: the first step sits in Julia type inference (`is_derived_type`/`type_more_complex`, then LLVM SLP) for 3.3 h (main thread 100 % cpu, 2 attempts each, killed). The same job on the include path (`run_stage3i.sh`, proto/jlenv) completed for both (rows above; wall 2.7e3 s as in Stage 2). It is independent of the merge (pre-merge image hangs equally); cause not diagnosed; use the include path for gate 5 until the image runtime-compile hang is understood. The initial MGRADSOLVE takes 551 s there.
- MG window: dt max 5.76e5 s; negative group fields of g2-g4 exist as in §34.2.6 (not examined here).

## Branch cleanup (25 Nov 2026)

- `scripts/proto/cleanup_branches.sh popiii-proto --do`: every local branch fully merged into popiii-proto was tagged `archive/<name>`. The branch and its worktree were then deleted: 53 branches considered, 53 archive tags.
- Kept: protected branches (iedef, logmass, mgprod, mgsmooth, prodpkg, popiii-combined, popiii-s6, and the multigroup session's live branches bezier, devtools, ruiz, noclamp, mgstart, prodfix, bezier-mgcufl), plus locked worktrees, worktrees with running processes, and worktrees with uncommitted or untracked files (e.g. combined, dynrelax). A few branches reported "not fully merged" by `git branch -d` keep their branch next to the archive tag.
- Remote branches were not touched.
- Restore any archived branch with `git branch <name> archive/<name>`.

### Branches NOT merged into popiii-proto (for Tom; nothing was deleted)

```
2026-11-24 prodfix2 | C12.4: SWDIAG census of c u_g <= 0 per group and zone with the most negative value (diagnostic; the MGCUFL floor stays
2026-11-24 prodfix | MLT tau gate: convcoef evaluates every chi_k with ZONE[] = k; occupation-probability quotients from ln differences (G2O
2026-11-24 ruiz | mg_scales! at the start-up step's own Delta t_0: the time term 1/(c rho dt) of the scale uses MGDT0 inside the initial rad
2026-11-24 bezier-mgcufl | C12.3 (side branch, NOT for merge): delete MGCUFL: c u_g carried as it is, q_g through _qd. MG steady solve fails
2026-11-24 mgstart | MGROUPS: inert zero-pivot diagnostics (MGC13DIR band/state dump, AD/FD J v columns, _qd underflow counter), docs 33 (C1
2026-11-24 noclamp | C11: audit of EDD_POSITIVE and MGCUFL (both fire; nothing deleted); SWEVER census, MGCUFL census switches, MGES own def
2026-11-24 mgsmooth | mgsmooth (diagnostic): van Albada for the source slope (all groups, grey), grey advection ids 3,4,5; docs 30.2
2026-11-22 roots | roots: closure-ablation diagnostics (ROOTSABL=A,B,C,D: SLEB off, SLIMP off, lagged NLOIT opacity ratio, star light off in
2026-11-22 mmfront | remap_lagfirst!: map the gas state through ln T (energy-content map gave zones without a temperature at the infall shoc
2026-11-22 frontband | popiii_m2c: ENVBAND=rc,s,f (static smooth band of finer zones in envlr, default off) and ENVREMAP=1 (one-time rebuild
2026-11-22 nlelim | NKRYLOV: NLELIM=1 nonlinear elimination of per-zone (T, E_r, x_H+, x_H2) before the global step (experimental, default o
2026-11-22 logratio | SPECVAR=alr (comparison switch): additive log-ratio unknowns for x_H+, x_H2 relative to atomic H; residual, update and
2026-11-22 failpat | failpat: diagnostics only (default off, bit-identical): CPLXFLOOR/CPLXFLOORHP/CPLXFLOORH2 species weight floors, FRDMAX
2026-11-22 precond | NKRYLOV preconditioner: Woodbury low-rank closure coupling (J = J_b + U E P)
2026-11-21 jaccheck | NKCHECK: exact AD J v (taken before any FD) against band and FD; AD column in the row probe
2026-11-21 tregion | NKGLOB: complete the trust region with the actual/predicted reduction test (reject + re-solve in a smaller radius; cap-
2026-11-21 ntrace2 | NWTRACE/NKSCAN diagnostics: per-iterate branch-decision flips (SDDEC=1) and a 1-D residual scan along the largest step 
2026-11-21 frdiag | diagnostics: NKCHECKJ (NKCHECK only from this jstep), ZFACE (ZEROSTEP F-row faces)
2026-11-20 run-zeul25 | popiii_m2c: zone abundance store sized max(2000, MGR) (2500-zone runs)
2026-11-20 rsremap | Restart into the moving mesh: conservative remap onto the Lagrangian first interface; mesh mode stored in the checkpoin
2026-11-20 linecons | ledger summary printed at end of run
2026-11-20 ciaaudit | CIA/H2-line opacity audit diagnostics (read-only, opt-in): per-process G2Opacity decomposition, frequency-resolved CIA
2026-11-20 z2fdiag | ZEROSTEP: zones 13-18 Er/F rows, zone state print, item4 old/new arrays at the start state
2026-11-20 dtdiag | SDTIE diagnostic: per-zone TIEW, h, f, dtau, chi, F/cE printed with SDSTATE (SDZONES)
2026-11-20 ctemp | ZDIAG4 opt-in diagnostic: per-zone energy budget + H2 line escape (applied vs thin vs free-fall Sobolev) (default off)
2026-11-20 jac22 | tl3_heat: scale-invariant P12/(Q12+P12) so cold-gas Dual partials are finite
2026-11-20 run-zbase1 | tl3_heat: scale-invariant P12/(Q12+P12) so cold-gas Dual partials are finite
2026-11-20 diag495 | tl3_heat: scale-invariant P12/(Q12+P12) so cold-gas Dual partials are finite
2026-11-19 perfprobe | Merge remote-tracking branch 'origin/popiii-combined' into perfprobe
2026-11-18 lagfix | docs: convergence note of the lagged-input removal
2026-11-18 z128fix | Merge stagecons d2bea37 (peq! :refresh of end-of-step derived arrays) into the z128 run line
2026-11-17 advgeo | Provisional switch ADVGEO: geometry-consistent interface values in advect!
2026-11-16 photfluct-38f | Trbdf2: DTSCHEME=sdirk2|be (default trbdf2, bit-identical off): L-stable alternatives under the DTERR controller,
2026-11-16 ionfs-v2 | docs: ionfs_post.jl usage, alarm, results over z300mm/z300g2/z100mm
2026-11-16 mm-evolved | docs: z300mm failure diagnosis and the fsz test (t_mm32/33): not recommended
2026-11-16 g2-sz-test | Merge branch 'g2-material' into g2-sz-test
2026-11-15 worktree-agent-a0ae5bb178304ed55 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-a102c01264220092f | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-a188c3cafd02dce75 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-a64ed232211a7f2b0 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-aac888e0e76d133fd | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-ab7961937d307d4a1 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-ab80e8acf277a6463 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-acacdde9ac8de52b0 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 worktree-agent-ae373cfa566e7b118 | Merge popiii-s6 into main (15 Nov 2026): Pop III accretion work — coupled implicit chemistry, 
2026-11-15 ionfs-implicit | docs: POPIII_IONFS_IMPLICIT (method, LW normalisation, tests, open issues)
2026-11-14 g6-globnewton | DTERRP2 opt-in (default off): it detects both orbit signatures but rejecting them does not let the step grow in t
2026-11-14 g6-grideq | Test branch: merge g6-globnewton cc749a6
2026-11-14 ionray-fs | POPIII_IONPRECURSOR: IONFS test results (t_ion1, 2040 steps)
2026-11-14 lagimp-gs | Merge branch 'lagimp' into lagimp-gs
2026-11-14 gridseg | GRIDSEG: non-finite interface velocities fall back to the gas velocity / rest (and reset the filter state), with a warn
2026-11-14 analysis-ionizing-precursor | Ionizing-precursor analysis: EUV formal solution, network photo-rate audit, note (t_c128c)
2026-11-14 radgroups-3g | docs/POPIII_RADGROUPS.md: trial results (t_mg3 vs t_c128c over 9161 yr), Z0Physics LW-band check, what remains
2026-11-03 main | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a01f0494aa6459ae1 | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a1e2978e8c35d31a8 | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a2b8d0e565206a671 | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a384e97b1fa33acaa | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a39df282c14d0e8be | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a5c3af01183d195df | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a62cb3a7d5489050b | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a851f78b887e7f78e | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-a9a71b59ab7e13e7f | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-ad8f13f5155565a4d | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-ae6e6abb954d04790 | Add a 20-minute talk beside the books
2026-11-03 worktree-agent-aec56e491469126f3 | Add a 20-minute talk beside the books
```

## Stage 4: TDC under MG (25 Nov 2026)

Gates and an ablation for e3c308a (TDC row returns a non-finite value, instead of throwing, where P = p_gas + f E_r <= 0 or g delta/H_P <= 0; replaces bb7e1c4's E_eq pressure) against 15f3b51. No julia code changed. `git archive` trees and images tree-e3c308a[-mg], tree-15f3b51[-mg] (nodes 8-10, cores 64-87, 8 threads, one job per node). Logs: docs/logs/proto/stage4/ (`lane.sh` driver, `*.perf.csv`, `perfsum.py/.txt`, `snapsum.jl`, `core_track.jl`, `*.snapsum.txt`, `*.core18.txt`, `bitid.txt`, NKCHECK and NWTRACE exception lists); runs in .../proto/stage4/ (the ablation runs: `PRINTEVERY=1 CONVDIAG=1 SNAPEVERY=2`; CONVDIAG did not abort any run).

**1. Bit-identity, 50 steps, grey** (compare_snaps.jl, 10 snapshots x 30 fields).

| state | result |
|---|---|
| zie3 z19zie3S8 | BIT-IDENTICAL (0 of 300 fields differ); no rejected non-physical iterate |
| zie1 S16_tdc (z19zie1S16_tdc) | NOT identical: first difference between steps 65085 and 65090, grows to 1e-3..1e-4 relative by 65130 (189 of 300 fields). Cause: 8 Newton attempts hit a non-physical iterate in BOTH trees, the same 8 (attempt 12 = jstep 65088, then 65094, 65100, 65106, 65112, 65118, 65125, 65131; NWTRACE): 15f3b51 throws `DomainError sqrt(-3.1e-14)` (caught by the Newton wrapper as a failed attempt), e3c308a gets `non-finite J v` and rejects. Both runs complete 50 steps with identical step counts and dt; the state differs at round-off after the first rejected iterate. Each tree reproduces itself bit for bit (old2 = old, new2 = new, with and without NWTRACE). |

So valid iterates are identical, and the only differences come from the rejected iterates (the two rejection paths leave different round-off in the retry); where it is not exercised (S8) the commits are bit-identical.

**2. Reproducer** (MG from the IC, zie1, MGROUPS=4, e3c308a, 35 steps, tree-e3c308a-mg image): no DomainError; 35 steps in 629 s, 25 Newton failures (22 TR + 3 BDF), 0 error rejections. dt at steps 17 / 18 / 19 / 20: 8.2e-2 / 2.83e-1 (rejected, retried at 7.1e-2) / 1.4e-2 / 7.1e-2 s; limiter T@3,4,99,100 and rho@4 (the IC dt is 1e-2..0.3 s from step 5 on, median 0.10 s). A second run with NWTRACE (22 steps): 23 failed attempts, 12 `LAPACKException(23)` (band-LU zero pivot) and 11 `non-finite J v` (jstep 4, 6, 21). The attempt at jstep 18 (the formerly fatal step) is a LAPACKException(23), not the TDC domain. The multigroup session's checkpoint m2c_icdom cannot be restarted here: all 60 attempts fail with LAPACKException(23) (the README marks the restart untested).

**3. NKCHECK=2 (5 steps, NKCHECKN=1 NKROWPROBE=0), 2-norm rel (eps x1):** grey S6_auto1 3.034e-10 (ref 3.03e-10); MGROUPS=4 on c5_dA 4.118e-07 (ref 4.11e-7; the MG reference of Stage 3 is c5_dA). Both pass.

**4. Ablation, zie1 under MGROUPS=4, 50 steps** from S6_auto1 (A, step 23300) and c5_dA (B, step 23420): default TDCPAR; TDC source off (`TDCPAR=0,1,1,1,0.01,1,0`, w stays 0); grey (TDC on, MGROUPS unset).

| run | accepted | Newton failures (TR+BDF) | dt median / min / max [s] | t_sim [s] | limiter (var, top zones) | w_max [cm/s] (zone) | max F_c/F_tot (zone) | max P_t/P (zone) |
|---|---|---|---|---|---|---|---|---|
| A MG default | 50 | 0+5 | 13.8 / 0.074 / 37.8 | 7.7e2 | rho 34, T 10, E_r 6; rho@14-18, E_r@18, T@46,47 | 3.9e7 (19) | 1 (core 13-20; 1.4 transient at interface 2) | 3.6e-2 (19) |
| A MG source off | 50 | 0+1 | 459 / 0.045 / 9.4e3 | 1.15e5 | T 50; T@42-47, 51 | 0 | 0 | 0 |
| A grey | 50 | 1+1 | 6.9e3 / 2.7e3 / 2.5e4 | 4.3e5 | rho 24, T 15, E_r 11; T@50,51, rho@40,41 | 7.4e6 (18) | 1 (13) | 1.4e-3 (18) |
| B MG default | 5, then STOP (60 attempts, step 23425) | 0+1 | 10.6 / 6.7 / 19.3 | 58 | E_r 5; E_r@18, 16, 14, 1 | 1.5e7 (20) | 1 (19) | 4.8e-3 (19) |
| B MG source off | 50 | 0+4 | 3.8e3 / 212 / 8.3e3 | 1.9e5 | T 50; T@44-47 (T@45 32x) | 0 | 0 | 0 |
| B grey | 50 | 0+1 | 253 / 34 / 7.5e3 | 7.6e4 | rho 22, E_r 22, m 6; m@2, rho@1,10,16,18 | 3.8e7 (19) | 1 (22) | 3.4e-2 (19) |

(Zones are 1-based; w, F_c, P_t are the snapshot maxima over SNAPEVERY=2 snapshots; "limiter" is the dtlim column of perf.csv per accepted step.)

Zones 18 and 47 (snapshots of the default MG run A, step 23302 -> 23350; the other runs agree):
- zone 18: r = 0.5995 Rsun, T = 1.37e8 -> 1.29e8 K, rho = 10.7 -> 27.9 g/cm3 (grey: 33.9 after its first step), tau_out about 6e11 (optical depth to the surface, kap of CONVDIAG), EOS branch 3 (hot stellar), F_c/F_tot = 1: the convective core. With TDC the core overturns (w: 4.5e3 -> 3.7e7 cm/s, P_t/P up to 3.2e-2; source off: ρ stays 10.71, T 1.372e8 K for all 50 steps).
- zone 47: r = 1000 Rsun, T = 8.0e3 K (source off 7.9e3, grey 6-12e3), rho = 1.12e-13, tau_out about 1.5 (a CONVDIAG estimate; the run's photosphere is zone 52, r 1668 Rsun, T_eff 7.2e3 K), u = -218 km/s, Mach 15.7 (peak Mach 22.7 at zone 51), EOS branch 1 (cold network), w <= 1e2, F_c/F_tot <= 1e-9: the supersonic infall layer upstream of the shock, in the H/H+ ionization front (zones 44-47). No convection there; it limits dt through T (T@46, 47) in every MG run.

Conclusions.
- TDC is the cause of the small MG step of the default run relative to source off: dt median 13.8 s vs 459 s (A) and 10.6 s (stopped) vs 3.8e3 s (B), while grey with the same TDC is 6.9e3 s / 253 s. The limiter moves from T@44-47 (front; source off: all 50 steps) to rho@14-18 and E_r@14,16,18 (core; default). The term is the TDC source of the convective core (zones 14-20, w_max at zones 19-20, F_c/F_tot = 1): the unrelaxed core (S6_auto1 and c5_dA have rho_c = 10.7, w = 0) overturns, rho_c 10.7 -> 28 in 630 s of the MG run (w grows over three decades in the first 100 s). Grey takes this overturn in its first step (dt about 4e3 s) and MG resolves it at dt of 10-40 s, because the MG dt starts from the front-limited ramp (dt 0.07 -> 2.6 s in steps 1-5 with or without TDC) and then the core limits it. This is the physical overturn (as in Stage 2b), not a defect of the TDC rows.
- B stops, not because of TDC code: step 23425 fails 60 attempts (dt to 1e-59) with the species rows x_H+ / x_H2 of zones 43-46 (equations 8, 9: corrections +-0.5 at dt -> 0, 23 Newton iterations alternating), the w row correction is 1e-2. There are no `NWT exception` lines (0 of 104 attempts), i.e. no TDC-domain rejection, and 15f3b51 (tree-15f3b51-mg image) fails identically (same dt sequence, same 60 attempts, 0 exceptions). It is the ionization-front chemistry under MG (the same zones as the T@45-47 limiter), reached only on the trajectory with the TDC core overturn; it goes to the multigroup session together with the front-limited start-up dt.
- e3c308a does what it should (no throw; S8 bit-identical; the S16_tdc rejections are the same 8 attempts as the old DomainErrors); the old DomainError of the multigroup reproducer (jstep 19 from the IC) does not occur, and the rejections there are LAPACKException(23) at the front/start-up (jstep 4-6, 18) and non-finite J v at the same places.

## Integration of main 6e912d8 (26 Nov 2026, branch `integ`, merge 2fffa0f of main into popiii-proto 478a3ab)

**What merged.** `git merge main`, no conflicts (the 3-way merge-tree check was right). Upstream adds: landmark drivers lm01-lm08, the validation drivers (`val_const_mdot`, `val_op03_acc`, `val_op03_henyey`, `val_hii_breakout_rhd`, `gr_instability_test`, `optionA_full_verify`), the modules IonRay (FullGroups), UnifiedNonLTE, ModelAtom (l-resolved), SpecFull (opt-in SPECFULL_LRES), explorer v82, plot scripts and the book. The only core-solver change is `TitanResidFast.jl` (+96 lines): opt-in `GR_CORR` (TOV/1PN gravity, `_gr_factors!`, applied in the momentum rows, the outer boundary row and `_tdc!`) and `HYDROSTATIC`. Both default off. The merged tree (git tree 267b91d7) is identical to the convection session's uncommitted trial `proto/wt_maintrial`, so its bit-identity runs (zie1 IC 40 steps and zie3 S8 50 steps against 478a3ab, 300 fields each, 0 differences, `proto/mainbit/cmp.txt`) apply to this tree. Option `GR_CORR`/`HYDROSTATIC` are read nowhere in `PopIIIRun`/`popiii_stack` (only the val_*/landmark drivers set them): the production stack cannot switch them on from the environment.

**Audit (read, not run).** Every interaction of the new upstream code with the proto changes since a7f37ef:

| interaction | verdict |
|---|---|
| `_gr_factors!` runs before `_tdc!` and uses `fedd` (= `c.fedd` when not AD_JV, the dual closure under AD_JV, as `_tdc!`'s own `AD_JV[] ? fedd : c.fedd`) | consistent |
| fgr multiplies `gk` and the gravity part of `lph` in `_tdc!` (the `(1-0.5mu) P.g` term stays unscaled in both the momentum row and TDC) and `fgk` in the momentum rows: the same factor where main applies it | consistent |
| Stage-4 TDC domain rejection (`Pm,Pp` non-finite) with GR on | holds in the common case: `_gr_factors!` has no log/sqrt and never throws, and NaN P reaches `HP`, `l`, the buoyancy. Gap: `_gr_factors!` forms its own `Pi` without the rejection, and `fgr` can become negative (`p_src` = 1 + r^3 P/(m_g c^2) with P < 0 big enough, or `w_rel` < 0). Then `gk <= 0` takes the `continue` in `_tdc!` AFTER the NaN was set: the row is trivial (R = w) and the iterate is not rejected. Without GR `gk > 0` always, so the rejection always propagates. Rare, not reached in the runs below. To fix: put the same domain test in `_gr_factors!` |
| fgr is evaluated on theta-centred `W.d,pg,er` (as the momentum row), `_tdc!` buoyancy uses the n-level state | the time-centring differs only between the two stages' factors, not a lag. Noted |
| GR gravity work in the energy row / ETOTMON | missing: only the momentum row sees fgr. The ETOTMON ledger with GR on does not close the GR work. The convection session fixes it |
| HYDROSTATIC vs the momentum row | the row drops inertia, advection and qf and keeps `pg` difference, gravity, `Sum chibar_g F_g / c` (MG: `Mg.frc`) and TDC `P_t`: the radiation and P_t couplings of the default row are kept. It breaks the momentum/energy pairing (the energy row keeps -P dV/dt with u = Delta r/Delta t while the momentum row has no u dependence: u rows have no u diagonal) |
| HYDROSTATIC vs Ruiz/band LU, NKCHECK | the u rows then have no diagonal entry in u: the band LU pivot order is the question. Not exercised by any proto gate. The upstream drivers that use it (val_op03_acc) run NKRYLOV without NKCHECK |
| main's use of `sc`, `trueres`, MGROUPS, FreeEnergyEOS | upstream drivers call `NewtonKrylov.configure!(...; activate = true)`, `TX.TDC_ON`, `tdc_alloc!`, `ALPHA_MLT`, `TX.TDCP`: all still exist; the drivers include the proto's TitanCore/Trbdf2 unchanged. `newton0!` now records `NEWTONERR` (inert). No driver uses MLTBUOY, COLDMLT, MLT_* or the deleted MLT block (grep: only comments and `ALPHA_MLT`, which is the TDC mixing length) |
| default-path coverage not in proto's gates | `val_const_mdot.jl` runs FreeEnergyEOS + TDC + ECOMPAT through `TitanDriver` directly, not through PopIIIRun: it is not covered by the five gates (smoke-tested below). GR with MGROUPS (fgr uses grey `er` and `fedd`; under MGROUPS `fedd` is the E_g-weighted mean): untested. ModelAtom/SpecFull/UnifiedNonLTE/IonRay: opt-in, not on the PopIIIRun path |

**Gates, integ (2fffa0f) vs 478a3ab, every new option off (nodes 4 and 11, TitanStack image, `scripts/dev/gates.sh --nocache`; gate 1 ran on the include path, "falling back", as for any NKCHECK run).** Output: `runs/t_integ/gates/summary.txt`.

| gate | result |
|---|---|
| 1 NKCHECK=2 zie1 S6_auto1 grey / MGROUPS=4 | 3.034e-10 / 4.109e-07 (refs 3.03e-10 / 4.11e-7) PASS |
| 2 IC 40 steps | step lines and tstate (12016356 B) identical to 478a3ab; also 0/300 fields differ (mainbit) |
| 3 restarts S16 / zie3 S8, 50 steps | identical to 478a3ab (tstate 12016356 B each); mainbit: 0/300 fields differ at S8 |
| 4 ETOTMON | S16 2.175e-03, S8 5.637e-04, both equal to 478a3ab |
| 5 MG fp3a1 40 steps | 40 accepted, step lines identical to a fresh 478a3ab run (`runs/t_integ/gates/ref/mgz3_40`), perf.csv dt identical (median 7.4e4 s; 775 tr failures cumulative). The documented "dt ~9e3 s" reference is stale; the criterion passes |

**Opt-in: GR_CORR=1, zie1 S16 grey (a wrapper, `runs/t_integ/wrap/m2c_gr.jl`, a copy of popiii_m2c.jl that sets `TitanResidFast.GR_CORR[]` before `PopIIIRun.main`).**
- NKCHECK=2, 3 steps: 2-norm rel 3.032e-10 with GR on, 3.038e-10 with GR off. The same noisy rows in both (w row zone 77 0.9986, the documented FB-kink row; F_r 4e-3). The AD J v is exact with GR on.
- 20 steps with ETOTMON=1: |sum imb|/sum thr 2.166e-3 (GR on) vs 2.180e-3 (GR off, same 20 steps); step count and simulated time agree to the printed 7 digits (the 20 steps span 6e4 s of an 8.75e12 s state); dt at step 63350: 2.96e3 s. At this state (R of order 10^3 Rsun) GR is a tiny perturbation, as expected; this does not test the strong-field regime. The ledger does not include the GR work (above).

**Driver smoke tests, merged tree** (`subconv/jlenv`, node 11, outputs in `runs/t_integ/smoke`, no driver edited; the drivers that hard-code `val/runs` ran through sed copies in `runs/t_integ/wrap` with the path and `@__DIR__` replaced):
- `val_const_mdot.jl` fiducial, MAXSTEPS=20: PASS (20 steps, t = 0.107 yr, dt 4.049e5 s); with `GR_CORR=1` also passes, same numbers to 5 digits (GR negligible at 0.5 Msun).
- `val_hii_breakout_rhd.jl`: hard-codes the output dir (wrapped); TEND_YR=30 PASS (11 steps) and TEND_YR=600 PASS (244 steps through the breakout, 287 s).
- `optionA_full_verify.jl`: hard-codes the output (wrapped); 12/12 PASSED.
- `landmarks/lm01`: hard-codes the output (wrapped); 6/6 PASS.
- Not run: val_op03_acc, val_op03_henyey, gr_instability_test, lm02-lm08 (campaigns).

**Floors, clamps and hard switches on the opt-in paths (core code; not changed, Tom decides).**
- `_gr_factors!`: density floor `d > 1e-40 ? d : 1e-40` (three places: the mass-energy loop, the interface loop, the outer interface); denominator clamp `gam2 > 0.05 ? gam2 : 0.05` (the 1 + u^2/c^2 - 2G m_g/(r c^2) factor); `val(rk) > 0 && val(xmk) > 0 && val(xmgk) > 0 || continue` leaves fgr = 1 (a silent switch to Newtonian gravity at that interface); `val(rmid) > 0 ? ... : 0` potential switch; `c.mu == 2 && P.cgrav > 0 || return` (any other geometry is silently Newtonian). All are non-smooth: the clamps have zero derivative in the Jacobian where active.
- `HYDROSTATIC`: a hard switch of the momentum row (not a clamp; see the pairing note above).
- Not core path: `val_op03_acc` clamps `dtime` to [1e3, 0.05 Tdyn] when not HYDROSTATIC; landmark drivers carry their own tolerances.

Also flagged for the convection session: explorer v82 lacks the v81 convection panels.

## Stage 5: GR/HYDROSTATIC consistency (26-28 Nov 2026, branch `grfix` from popiii-proto 9e3b399; commits 9e9bf3c, 78bb55e)

Closes the three findings of the integration audit above (floors/clamps in `_gr_factors!`, GR work missing from the ETOTMON ledger, HYDROSTATIC breaking the momentum/energy pairing and leaving the u rows without a diagonal). Both options stay opt-in and default off; with them off the tree is bit-identical to 9e3b399. Logs: `docs/logs/proto/grfix/`; runs `/zpool/nvme/data/tabel_scratch/titan_popiii/proto/grfix/`.

**What 9e9bf3c changed** (`julia/TitanResidFast.jl`, line numbers of the grfix tree).
- `_gr_factors!` (947-1010): the three density floors `d > 1e-40 ? d : 1e-40`, the denominator clamp `gam2 > 0.05 ? gam2 : 0.05`, the potential switch `rmid > 0 ? .. : 0` and the silent `continue` that left fgr = 1 are removed. Domain rule: fgr is defined where the iterate is physical, i.e. rho > 0 and P = p_gas + f E_r > 0 in the zones (the Stage-4 rule of `_tdc!`), r, enclosed masses > 0, 1 + u^2/c^2 - 2 G m_g/(r c^2) > 0, and the factors w = 1 + (eps + P/rho)/c^2 and 1 + 4 pi r^3 P/(m_g c^2) > 0. Elsewhere fgr = NaN, hence every row that uses it is non-finite and the Newton iteration rejects the iterate (no floor, no switch to Newtonian). The mass-energy accumulation turns NaN from the first non-physical zone outward.
- r -> 0 limit (976-985): at a regular centre (interface ngrs with r = 0) fgr takes the exact limit from the first-zone centre values, m_g/m -> 1 + eps_c/c^2, 4 pi r^3 P/(m_g c^2) -> 3 P_c/(rho_c c^2 (1 + eps_c/c^2)), 2 G m_g/(r c^2) -> 0, instead of the previous fgr = 1 at r = 0. A non-regular inner boundary uses the one-sided first zone.
- `_tdc!` (1041-1044): the trivial-row test is now `gk <= 0 && continue`; a NaN gk (fgr outside its domain) no longer takes the `continue`, it falls through to a non-finite HP, l and row and is rejected (this was the audit's "gap" case). The gravity part of `lph` and `gk` carry fgr as before.
- GR work in the energy ledger: `gravface` (2192-2205) books, with `GR_CORR`, the work of the force the momentum row applies, g_j m_j (u_j - u_rel,j) with g_j = fgr_j G4 xm_j/r^mu + g0, and the potential drop carried by the mass flux as fgr_j times the self-gravity part of the Newtonian drop (the uniform field g0 unscaled); the free-surface half-zone term (2225) carries fgr too. For fgr = 1 it is the Newtonian expression. The 1PN force has no global potential, so there is no exact discrete binding energy: this is the explicit exchange term of the monitor. The gas-energy ROW is unchanged (first law -P dV with the compatible kinetic term adjoint to the momentum row, which already contains fgr): the row needs no GR term, only the ledger did.
- HYDROSTATIC (residual! 1601, 1646, 1774-1791, 1801-1818, 1846-1848; energy flux 2147-2156; `kin4` 2162, used in `etot_row`, `energy_imbalance`, `etot_monitor`, `stage_diag`): the momentum row (hydrostatic balance: p_g difference + gravity (x fgr) - sum chi F/c + P_t difference) now fills the radius row `ir`, and the u row is u's definition `(rn - ro)/dt - u` (lgrid = 3; `error` otherwise), so u has its diagonal. Energy pairing: no AV stress (`qf = 0`), and no kinetic energy anywhere in the energy rows and ledger (the du2 term, the advected 0.5 u^2, the KSTAR source, the kinetic flux 0.5 u^2 and `kin4` are zero): the gas row is internal + radiation + gravitational with -P dV/dt, u = dr/dt.
- Env keys (`julia/popiii_run_body.jl` 646-656): `GR_CORR=1`, `HYDROSTATIC=1` (opt-in, default off); see docs/POPIII_SWITCH_INVENTORY.md.

**Gates.** Cores 64-87 only, 8 threads per job, <= 3 jobs; CPU. All pass; code was not changed after 78bb55e.

| gate | state / invocation | result |
|---|---|---|
| bit-identity, options off, vs 9e3b399 | zie1 IC 40 steps; zie3 S8 50 steps (compare_snaps, 300 fields each) | BIT-IDENTICAL both (`bit_cmp.txt`) |
| gr_instability_test | gr/gr_instab.log | ALL PASSED |
| gr_domain_test.jl | uniform 1e5 Msun sphere: weak, compact (R = 5 Rs, fgr_c 1.0167), 1PN breakdown (R = 0.2 Rs: NaN, rows non-finite), centre limit | GR DOMAIN TEST PASSED, exit 0 |
| NKCHECK=2 grey, GR_CORR=1 | zie1 S16 (cklib), 3 steps, eps 1e-5 | 2-norm rel 3.032e-10 (baseline before the fix 3.032e-10; GR off 3.078e-10 in this tree). max rel per equation: r 1.9e-10, m 4.0e-11, rho 4.7e-5 (zone 1), u 1.4e-7, T 1.6e-8, E_r 3.5e-9, z_H 3.7e-10, x_H2 2.2e-9; F_r 3.9e-3 (outer boundary zone 101; 3.2e-4 with GR off; present at HYDROSTATIC=0 below), w 1.0 (zones 77, 98-100: the documented FB-kink rows; they scale with eps). With eps 1e-6 (`nkcheck_s16_gr1_eps1e-6.txt`): rho 1.4e-9, u 3.3e-8, T 6e-9, F_r 3.2e-3, rows 1-3 of eq rho/u 5e-10 at most; the eps 1e-5 rho value at zone 1 is not reproduced at eps 1e-6 (iterates differ), so it is the FD step, not the AD |
| NKCHECK=2, HYDROSTATIC=1 | `val_op03_acc` seed (OP03 0.5 Msun, R = 35 Rsun, n = 100, lgrid = 3, TDC, NKRYLOV, step 1 of the relaxation; wrapper `val_op03_acc_gate.jl`) | 2-norm rel 3.041e-9. r 7.3e-9, rho 1.4e-7, u 2.0e-10 (u row = definition row, zones 1-104), T 9.8e-9, E_r 6.6e-7, z_H 1.5e-5; m row is identically zero (no row). F_r 0.73 at the outer boundary zone 101, eps independent, identical to HYDROSTATIC=0 on the same state (F_r 0.68, 2-norm 3.041e-9): pre-existing, not HYDROSTATIC. Before the fix the u rows had no diagonal and this state was not NKCHECK-able |
| ETOTMON, S16, 25 steps (50 stages) | GR_CORR=1 vs 0, `ledger.py` | sum imb/sum thr 2.166e-3 vs 2.180e-3 (INTEG, before the fix: 2.166e-3 / 2.180e-3); max G 1.7e-2 vs 2.6e-2, median G 1.0e-2 vs 9.8e-3. At R of order 1e3 Rsun GR is a tiny perturbation: the equality shows the ledger is not degraded, the strong-field regime is covered by gr_instability_test |
| ETOTMON, HYDROSTATIC=1 | same OP03 seed, 10 relaxation + 10 accretion steps, 20 solves, GR_CORR=0 / 1 | sum imb/sum thr 1.24e-6 / 1.83e-6; median |G| 6.2e-5 / 5.8e-5, max |G| 4.3e-4 / 4.1e-4 (closure at the 1e-6 level; GR at 0.5 Msun is negligible) |
| julia/tdc_tests | t4-t9, t10_lresp, t11, t12, mesa_compare | PASS lines (FAIL 0): 9, 5, 3, 1, 3, 16, 15, 15, 20, 2; all exit 0 (`tests_summary.txt`). `t10_lresp_state.jl` exits 1 with `UndefVarError LRESP_MAT`: it needs a variable set by a driver (not a stand-alone test, not in t0_units) |
| val_const_mdot smoke | MAXSTEPS=20, GR_CORR=0 and 1 | both exit 0, 20 steps, t = 1.066206e-1 / 1.066207e-1 yr, dt 4.0490e5 / 4.0491e5 s (GR negligible at 0.5 Msun) |

**Not done / limits.** HYDROSTATIC with Ruiz scaling/band LU was exercised only by the single NKCHECK iteration above (no long hydrostatic accretion run). No multigroup (MGROUPS) run with GR_CORR. The GR ledger term is an explicit exchange term, not an exact binding-energy difference. The audit's "Floors, clamps and hard switches" list above is now obsolete for `_gr_factors!`; `HYDROSTATIC` remains a hard switch of the momentum row by design.

## Stage 6: TDC w row under MG (29 Nov 2026, diagnosis only; no code change)

Question: why does `NKCHECK=2 MGROUPS=4` at zie1 S6_auto1 give an AD-vs-FD mismatch of 4.4e-3 on the w row of zone 50, flat over eps x0.1..x1e-4 (gate 1, be7f939/a5dfe82)? Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/proto/wz50/probe{1,2,3,4,5}` (include path, cores 72-79, NKROWPROBE=2 NKROW=18,50 NKPZ=..., eps 1e-5 and 1e-7).

**Finding: not a TDC defect; the cause is the value of the Eddington factor f of the total rows, which differs between the Float64 residual and the Dual (AD) residual under MGROUPS (the C24/C25 closure family, multigroup code).**
- Column probe (probe2, eps 1e-7, row w zone 50, iterate w = 8.8e-10, F = -791..-847 cm/s so not at the FB kink): FD(eps) = FD(eps/10) ≠ AD for the columns E_g2 and r of zone 49 (2 %), E_g3 zone 51 (8.6e-4), E_g1 zone 49 (2.4e-4); only column E_g3 zone 50 is FD-limited. Entries are the P = p_gas + f E columns of the interface-50 stencil (zones 49, 50) and of interface 49. A converged FD that differs from AD means the two paths evaluate different functions.
- Values at the interface (probe5, `TDCIFDBG`, same state, Float64 vs Dual call of `_tdc!` at k = 50): T, rho, p_gas, E (ern), kappa_eddy (mg_kappa_eddy, 0.045523462588), g, all identical to every printed digit. Only f differs: f[49], f[50] = 0.5245862, 0.6983042 (Float64: `c.fedd`, written by `mg_eddfac!`, PopIIIRun.jl:1208-1260, weights `TX.MGEN`, opacity from the TF arrays `chifn/xkpn/plfn` rebuilt per group) against 0.5245352, 0.6983134 (Dual: `mg_eddfac_dual!`, MGRad.jl:547-590, weights `M.egn`, opacity from `W.chifn/xken/xkpn/plfn`). Relative difference 1e-4 in f gives Pm 3.81483 vs 3.81447, dlnP -0.524802 vs -0.524692, lph -0.534021 vs -0.534051, and sup = 3.2212e-6 vs 2.9462e-6 (-8.5 %, cancellation between dlnP and lph), F_k = -847.4 vs -791.1, so the row value 2F differs by 6.6 % between the two evaluations at the same x. The same f value mismatch is present in every row that uses f (momentum, energy); it is visible in the w row only because sup is a difference of two nearly equal terms (the u row passes at 8.8e-8).
- Grey: `EDDFAC_DUAL` and the Float64 closure are the same function, no such value mismatch, no plateau.
- The TDC code reads f the same way as all other rows (`AD_JV[] ? fedd[k] : c.fedd[k]`, TitanResidFast.jl `_tdc!`, the Pm/Pp line); kappa_eddy, buoyancy thermodynamics and P are consistent. No change made; defaults bit-identical by construction.
- Not proven causally: an attempt to force the Dual path onto the Float64 f values in `_tdc!` only (probe6) altered the Newton path and used a stale `S.c.fedd`, so it is inconclusive and was discarded. The decisive test belongs to the closure owner: make `mg_eddfac!` and `mg_eddfac_dual!` agree in value at the iterate (f[49] 0.5245862 vs 0.5245352 at S6_auto1), then the w row (and F_g rows 1.5e-3..2.3e-2) should lose the plateau.

## MG default (29 Nov 2026; Tom's decision, design of C23 §43)

The production default is multigroup through the run launcher. `MGROUPS` is a load-time key, so it stays out of `popiii_stack.jl`.

- **How a run proceeds** (`scripts/popiii_run/iceulrun.sh`):
  - It starts grey from the IC.
  - After every grey segment the launcher probes the checkpoint with `MGROUPS=$MGN MGSTART=probe`. `MGN` defaults to 4.
  - When `MGSTART=criterion` holds, the stack's default criterion (min Δτ_g ≥ 1 in zones 1–10, §43), this segment and all later ones run with `MGROUPS=4`. The first of them takes the one implicit-Euler radiation step (`mg_radsolve!`).
  - A checkpoint written by an MG run carries the sidecar `m2c_<name>.mgswitch`, so a restart from it stays MG.
- **The launcher marker.** The launcher sets `TITAN_LAUNCHER=iceulrun`. A run of the production stack without it, and without `MGROUPS`, prints `grey: MG switch is done by the launcher (iceulrun.sh); this run was started without it and stays grey …` so that it cannot stay grey quietly. The line is print only and leaves the solution bit-identical. `MGROUPS=<n>` on an ineligible grey state is refused by `mg_start_check!`.
- **An in-process switch** would need `MGROUPS` to stop being a load-time key. That is a separate design step and not done.
- **Merged before the flip:** C25 (mgexact 2110fb3, merge 8be1e57):
  - the lagged closure is deleted;
  - the MG closure now reads the iterate's star light, so the F_g AD/FD rows are ≤ 1.8e-4 at S6_auto1;
  - the MG checkpoint carries the held MG records.
- **Gate changes** (6403460): the ε scan gains ×20, ×30 and ×50; F_r and F_g1–4 are off the known-open list.
- **Known open:** restart bit-identity, grey and MG. The differences are 1e-4–1e-5 in the thin outer zones (NLOST, SLDIAG, GASQ, YQB). C26 is working on it, together with the grey star-light lag. Its fix will re-baseline the grey reference, as Tom approved.

## Stage 7: species mixing (29 Nov 2026, branch `fin-mix` from popiii-proto 361e47e; commits 02a37bc, 5cff7f5 + diagnostics)

Logs docs/logs/proto/finmix/ (gate summaries, patch-test metrics, `an.py`); runs in /zpool/.../proto/finmix/ (cores 64-87). Labels: [measured], [reasoned].

### What changed
- **Non-coupled network species are mixed (`mixtail!`, PopIIIRun.jl, in the `HOTON` block next to `hotburn!`).** The species the hydro Newton does not carry are the HD tail (x_D+, x_HD) of `m.x` (advanced by the operator-split `chem!`, HDCHEM). The free species of the coupled zones (H-, H2+, He+, He++, Li, ... ) are CK functions of the coupled x_H+, x_H2 [read], which carry the turbulent mixing in their Newton rows (M3b/M3d); they get no second mixing. After `cpl_chem!`, with the converged w of the step, the tail is mixed with D = α_D ℓ w (`sd.lcv`, `sd.vcv` of `TX.step_diag`, the same D as `SM.mix!`), by `SM.mix_species!` (∂x/∂t = ∂_m[(4πr²ρ)² D ∂_m x], one implicit tridiagonal solve, Σ dm x conserved). The tail does not enter the EOS, so e is fixed trivially. D nuclei: x_D0 = D/H − x_D+ − x_HD with D/H uniform, so Σ dm over the three D forms is conserved when the tail is.
- **Where it acts.** Interfaces with w > 0 whose two zones are both network zones (`!eqzone`). Table and hot zones (eqzone = true) keep D = 0 at their interfaces: their x is recomputed from (ρ, T) every step (`x_from_table`, the HD fractions of an eqzone are the equilibrium of the step), their D lives in the stellar Y that `mix!` mixes. Decoupled network zones (Newton fallback, `CPLZ` false) get the tail mixing like the others; their free species are advanced by the split chemistry without a turbulent term [not changed].
- **No-op where nothing changes [reasoned, checked].** `tdc_mixing_on()` is true only when some interface with WTN > 0 has different tail values on its two sides; otherwise F = c(x_k − x_k−1) = 0 and δ = 0 exactly, nothing is evaluated (no extra `step_diag` residual). Without convection (w = 0 everywhere) the run is therefore bit-identical to 361e47e (no code path touched).
- **Persistent state: none added.** D is computed at the end of the step from the converged w (`TX.WTN`, already in `aux.tdc` of the checkpoint) and the same step's `step_diag`; `SG[].Dmix` (checkpointed in `matstate.star`) keeps its meaning. A restart reproduces the mixing from the checkpointed w.
- **Deleted: `bridge`, `tmax`, `capmix` of `StarMaterial.mix!`** (StarMaterial.jl: the kwargs, the contiguity/gap-filling block, the partial-mixing λ block, the capmix dt cap, the `lambda_mix` field; the three validation drivers s5_run.jl, val_op03_acc.jl, val_const_mdot.jl call `mix!(m; sd)`). `hotburn!` calls `SM.mix!(sg; sd)`. `MIXLOG=1` (diagnostic print of mix! and mixtail! per step) is the only new key; no stack default.

### Patch test (task 2; 200 steps, include path, 8 threads, MIXLOG): [measured]
| window | variant | dt median / min [s] | Newton fail (Δ), rej | λ (tmax) | interfaces D>0 | X_c end | cons max |
|---|---|---|---|---|---|---|---|
| S16_tdc (TDC-relaxed, core mixed) | patches (bridge 4, tmax 0.02, capmix off) | 97.4 / 55 | +30, 0 | min 0, median 1e-4 (all 200 steps < 1) | 66 | 0.74534 | 7.8e-16 |
| | bridge 0, tmax Inf, capmix on | 92.9 / 32 | +30, +1 | 1 | 57-59 | 0.74534 | 7.8e-16 |
| | bridge 0, tmax Inf, capmix off | identical to the previous row (the dt cap never acted) | | | | | |
| S16 (restart without w, core overturn) | patches | 3491 / 199 | +15, +1 | median 1.6e-3 (94 % of steps < 1) | 50-64 | 0.74521 | 6.1e-16 |
| | no patches | 2061 / 161 | +15, 0 | 1 | 50-61 | 0.74535 | 4.3e-16 |
- Newton failures, rejections and conservation do not differ. The dt differences are the phase of the sawtooth of the dt controller on the envelope front (zones 54-56, Stage 2c A), not a mixing effect: the S16_tdc trajectories are identical up to step 65225.
- **`tmax` is harmful here, not protective.** λ ≈ 1e-4-1e-3: `maxdT` measures |ln T_new/T_old| of the whole fixed-e re-solve, which is 7-15 % (median `dEmax`; up to 0.32 in S16_tdc, 1.97 in S16) with and without the patch, even for round-off ΔY; the 2 % cap therefore shuts the mixing off (X_c stays 0.74521 where the unpatched core is homogenised to 0.74535, the TDC-relaxed value 0.74534).
- **`bridge` invents D.** In S16_tdc it adds 8 interfaces with D > 0 where TDC has w = 0 (66 vs 58): an invented sub-grid rule against the repo rules; the TDC w row is continuous, so there are no flicker gaps to fill.
- **`capmix` was already off** in every caller (identical runs).
- Open [not changed]: the fixed-e T re-solve in `mix!` changes T of a zone by a median 7-15 % (max 2.0, a factor 3 in T) every step, with or without mixing. It is the re-solve of the stellar EOS against the e that the hydro step left (hot/table blend band suspected, not diagnosed); it is not a patch effect. Needs its own study.
- Not tested: a state with a growing core boundary under TDC; the S16 overturn is the closest available. If one appears with rejected steps tied to ΔY, the answer is a fix of the T re-solve, not a re-introduced cap.

### Gates (tree 5cff7f5 vs 361e47e, `scripts/dev/gates.sh --ref 361e47e --nodes 8,9,10 --nocache`; images fin-mix-5cff7f5[-mg]; tail diagnostics added after: no semantic change) [measured]
| gate | result | 361e47e / reference |
|---|---|---|
| 1 NKCHECK grey S6_auto1 | 3.034e-10; per equation all <= 1e-3 (w 6.4e-03 z98 known-open) | 3.03e-10 PASS |
| 1 NKCHECK MGROUPS=4 | 4.109e-07; all eq <= 1e-3 | 4.11e-7 PASS |
| 2 bit-identity IC 40 steps | DIFFERS (step lines + tstate) | expected: w > 0 from step 0 (38-67 interfaces), tail non-uniform, max abs. change 8e-12 on x ~ 3e-7 |
| 3 S16, S8 50 steps | complete, 50 steps, differ from 361e47e | S16 (hot core): patches removed + tail mixing; S8 (no hot zone): tail mixing only, 55-60 interfaces |
| 3 S8 vs fixed grey md5 | **e10a8dc1cde9ecf7e521bb2b4c7641d1** | 9669007472853bdc54757d1dc57780c3 (361e47e reproduces it): a deliberate change by the tail mixing; re-baseline is the owner's decision |
| 4 ETOTMON S16 / S8 | 2.138e-03 / 5.637e-04 | 2.175e-03 / 5.637e-04 PASS |
| 5 MG window fp3a1 40 steps | 40 accepted, dt median 6.62e4 s, TR/BDF fails 9/0 | >= 0.8 x 5.39e4 PASS |
- The gate's first run (commit 02a37bc, before the uniform-tail guard) gave the same table and the same S8 md5.
- `julia/tdc_tests` t4-t12: all PASS (failures 0, exit 0; mesa_compare PASS lines).

### Conservation [measured]
S16_tdc window, 200 steps (`t7_cons`): per-step change of Σ dm Y_i over all stellar-network species (H, He, D, ... nuclei) in `mix!`: max 7.8e-16 relative; of Σ dm (x_D+, x_HD) in `mixtail!`: max 4.5e-16 (35-37 interfaces). A window ledger including the accretion/boundary fluxes was not built: the mixing steps are conservative to round-off, the advection (`advect_species!`) and burning are untouched.

## Stage 8: cleanup (29 Nov 2026, branch `fin-clean` from popiii-proto 361e47e)

Recover any deleted file with `git show <commit>:<path>` (commit = last commit that touched it).

### Deleted (obsolete: they ran on the local MLT block / Z0Gas convection, which Stage 2 removed; `TX.CONVECTION[]` without the w unknown now means NO convection, so they no longer reproduced their results)
- Quasi-star Z0Gas line, last commit `1889108` (20 Oct 2026): `julia/qstar_run.jl` (set `TX.MLT_NOINFALL`, an error since Stage 2), `QuasiStarSetup.jl`, `extend_grid.jl`, `newtrace.jl`, `qstar_compare.jl`, `test_run_convention.jl`. TDC needs the NetGas hot branch (`_buoy_zone`, LResp); the Z0Gas quasi-star envelope is radiative in this code. Kept: `qstar_analyze.jl`, `qstar_summary.jl` (readers of old snapshots; `export_report_data.jl` includes the latter), `to_adaptive.jl`, `stepdiag.jl` (its `QS_CONV` line removed), `infall_tests.jl`.
- `julia/outdated/` (`etotal_run.jl`, `etot_check.jl`; ETOTAL/ETASW, deleted 21 Nov), last commit `e3a6b8e`.
- `scripts/subconv/` M1-M3 one-off diagnosis, pilot and wall scripts (they read deleted keys `TDC=1`, `MLTBUOY`, or the removed cv_* fields): `33a06cc`: branches.jl; `4411127`: diag_analyze.sh, diag_chain.sh, diag_cmpstate.jl, diag_epoch.sh, diag_layer.jl, diag_md.py, diag_nonnet.jl, diag_prodcmp.jl, diag_radbudget.jl, diag_resol.jl, diag_rtest.sh; `f574e76`: lresp_nksummary.sh, lresp_run.sh; `250eb24`: lresp_pilot.jl; `bbb60b9`: m2run.sh; `70777b7`: m2snap.jl; `9b224b6`: m3betot.py, m3bnwt.py, m3bsummary.sh; `8a6462f`: m3blane.sh; `b2c9799`: m3blocal.jl; `faa8133`: m3brun.sh; `da98166`: m3bsnap.jl; `f7aaab7`: m3dbgrun.sh, m3dbgsummary.sh, m3dbgsync.sh; `cf584c8`: m3wall_att.py, m3wall_attshow.sh, m3wall_bitid72.sh, m3wall_profile.jl, m3wall_run.sh, m3wall_tscale.jl, m3wall_variants.sh, m3wall_xh.jl; `2bbc922`: m3wall_dtnwt.py, m3wall_wchg.jl; `8d2c6c5`: mgint_kappa.jl, mgint_run.sh; `c523e91`: shocktable.jl. Kept: `bitid.sh`, `compare_snaps.jl`, `m4run.sh`, `m4export.sh`, `m4compare.py`, `m4extra.jl`, `replay.sh`.
- `VEFIMP` guard in `popiii_run_body.jl` and `VEFIMP=1` in `scripts/proto/config_grey.env` (the key was already gone; `VEFIMP=0` used to be an error).

### Ported / kept
- `scripts/abnfig/abnfig.py` page 3 reads the current cv_* list of `julia/runrec.jl` (`CVFIELDS`): `cv_nab` replaced by `cv_nab_raw`, the MLT-gate panel (`cv_w_tau`, `cv_w_inf`, `cv_w_th`, `cv_hs_w`) replaced by the TDC turbulence panel (`cv_w`, `cv_vconv`, `cv_PtP`); absent fields plot as NaN.
- `julia/landmarks/lm06_begelman08_quasistar_and_darkstar.jl`: `TX.CONVECTION[] = true; TX.TDC_ON[] = false` (= no convection) now says so (`CONVECTION[] = false`); identical solution.
- `julia/z0_jac_check.jl`: the `CONV=1` MLT test block deleted (the Z0 Jacobian check itself is unchanged).
- `s5_run.jl` (already installs w and TDC itself; header mentions of RCAP/HSDISC removed), `s4_star.jl`, `val_*`, `ProblemSetup.jl`, the landmarks: no stale key; they set `convection = true` and install TDC as `popiii_run_body.jl` does.
- Comments naming deleted keys (`MLT_RCAP`, `ETASW*`, `VEF_BG`, `convcoef`, `COLDMLT`) reworded; `grep` for the deleted-key list over `julia/` and `scripts/` finds only the run descriptions in `scripts/explorer/panel_manifest.py` and the word "Henyey-MLT" in `tdc_tests/t11_henyey.jl`.
- A static check (`Module.name` for every alias `TX/TC/TD/TM/PM/PS/SM/...` in `julia/`, `scripts/`, against the loaded modules) finds no reference to a removed name in the kept files; all 217 `.jl` files parse, all `.sh`/`.py` scripts pass `bash -n` / `ast.parse`.

### popiii_regress.jl (SOD/SUBC/SUPC, `phase6_run.jl pure`): re-baselined; NOT a regression
Run at 361e47e (`.../proto/finclean/reg`): SOD 1938 steps vs 396, SUBC 899 vs 587, SUPC 703 vs 713 (-1.4 %, ok). Physics metrics: every SUBC and SUPC row at all acceptance times (shock position, spike position, precursor, width, T, rho, Trad) is within the unchanged tolerances (largest position error |dx|/L: SUPC precursor 2.3e-3 at t = 4000, limit 5e-3; largest relative T/rho error 4.2e-3, SUBC T_pre at t = 5400, limit 1e-2); SOD acceptance rows t = 0.1, 0.2: largest |dx|/L 4.6e-3 (r_head at t = 0.2, limit 5e-3: little margin; r_head is the rarefaction-head position); SOD L1 vs the 4000-cell HLLC reference at t_final: rho 5.66e-3 (limit 8.5e-3), p 6.88e-3 (limit 1.15e-2), better than before (8.20e-3, 1.09e-2).
Bisect (SUBC; 8 threads, one run per commit, `.../proto/finclean/bis`): `e3a6b8e^` 587, `e3a6b8e` (internal energy only) 587, `b482bdc^` 587; **`b482bdc` (22 Nov, peq predict!: zone widths and zone masses extrapolated in log) 896** (and SOD 397 -> 1862); `700e60e` (Stage 1) 896; `496f3c0` 896; Bezier `0a3aec9` 998; `6c3540b` (before the lagged-closure deletion) 954; HEAD 899. `ECOMPAT=1` at HEAD (not the benchmark configuration) hits jstepe 999. So the step counts moved because the predictor changed (smaller steps, 1.5x SUBC, 4.7x SOD) and the Bezier source and later closure changes moved them by about 10 %; no physics metric moved outside tolerance. SOD rows at the Fortran reference time 0.5 are `info` (after the wall reflection): the old and new runs differ there (r_shock 1.813 vs 1.167) because the reflected shock jumps by 0.65 in 3e-3 of time and the snapshots sit at 0.5034 vs 0.5000; the relative L1 against the 4000-cell reference at those snapshots is better with the new predictor (t = 0.5: rho 6.6e-3 -> 6.1e-3, p 9.2e-3 -> 8.2e-3; t = 0.8: rho 8.3e-3 -> 6.4e-3, p 9.1e-3 -> 6.2e-3).
`julia/popiii_regress.jl`: REFSTEPS = SOD 1938, SUBC 899, SUPC 703 and SOD_TFINAL = 1.100270952 (the run stops at the first step past tmax), reason and commit in the file header; the physics tolerances and limits are unchanged.

### noh_test.jl in T0
Cost: with TITAN's own rows (the T0 default until now, no ECOMPAT) n = 100 took 48.6k steps, 425 s on a box at load ~23, and gave a shock ratio of 0.72 (the old rows; not a configuration of the prototype any more). With the compatible rows (the prototype's rows; the test now sets them, no env) the step size follows the wall zone's self-similar heating (dt ~ 3.5e-4 t), so the step count scales with the zone width and hardly with the run length: n = 50 32.7k steps / 314 s (shock ratio 0.990, plateau T/T_RH median 0.927, rho 0.915), n = 100 62.8k steps / 500 s (0.966, 1.048, 1.078); the n = 200 value in docs/POPIII_ENERGY.md section 2(b) is 0.978 / 1.020 / 1.019. Default is now n = 50 (GATE_NOH_N), with PASS/FAIL acceptance in the test (shock ratio 0.95-1.03, plateau medians 0.90-1.10, pre-shock rho 0.98-1.02); `tier_t0.sh` counts FAIL lines. Result is not monotone in n: the check is a gross-error gate, not a convergence study.

### Kept drivers: load and short runs; T0 gate (29 Nov 2026, run `.../proto/finclean/gateT0`, cores 104-127, 3 slots)
- T0 tier (`scripts/proto/gate.sh T0`): 50 PASS, 0 FAIL, exit 0. Units: tdc_t4..t9, mesa_compare, t10_lresp, mg_groups, slabflux, subzone all PASS (counts 9/5/3/1/3/16/2/15/14/38/8); `popiii_regress.jl` ACCEPT (0 FAIL after the re-baseline; the regenerated snapshots reproduce SUBC 899 steps); `noh_test.jl` n = 50 PASS (shock ratio 0.9905). `tdc_tests/t11_henyey.jl` (15 PASS) and `t12_n2lte.jl` (19 PASS) run separately (not in `t0_units.txt`): all julia/tdc_tests PASS.
- `landmarks/lm06` 3/3 PASS (236 s); `z0_jac_check.jl` coloured AD = dense AD, FD 1.5e-6; every other kept `.jl` file at least parses (217 files).
- **`s5_run.jl` (and `popiii_tests.jl` `s5_zams15`, full tier) is BROKEN by the solver, not by a stale key; NOT fixed here.** `M=15 R0=2.2 INT=trbdf2 CONV=1e-8 EFRAC=5 DXMAX=4e-3` (the test's settings): relaxation reaches "relaxed at step 49" at `a7f37ef`, `699cb5d`, `f91d128`; at `8be1e57` and HEAD it stops at step 25 with `DomainError sqrt(-1.5e18)` in `TitanCore.eddfac!` (ray geometry `sqrt(rp[l]^2 - p[j]^2)` of a Newton iterate with a slightly inverted zone). Bisect: the break is in the merge `8be1e57` = mgexact (`01e219b` item 1: the closure is recomputed from the Newton iterate in every `update!`; before, `s5_run` ran the lagged closure, VEFIMP unset). A domain-safe `sqrt` (NaN, as the TDC does) turns the throw into a Newton rejection but the step then fails to converge after 6 attempts (jstep 26, t = 1765 s), so the iterate is not just unlucky: the isolated 15 Msun polytrope relaxation does not converge with the consistent closure at this step. Not reverted (it would change `TitanCore.jl`). Needs the closure owner (C25); the same closure change may affect `val_op03_*` ZAMS runs that used the lagged path (the §45 inventory did not run `s5_run`).

## Stage 8b: s5_run after the lagged-closure deletion (29 Nov 2026, branch `s5fix` from popiii-proto 361e47e; task C27)

`s5_run.jl` (the S4/S5 ZAMS star, also `popiii_tests.jl` `s5_zams15`: `M=15 R0=2.2 MFLOOR=1e-12 INT=trbdf2 CONV=1e-8 EFRAC=5 DXMAX=4e-3`) relaxed at a7f37ef, 699cb5d and f91d128 (step 49) and died at step 25 from 8be1e57 (mgexact item 1, 01e219b: the closure is recomputed from the Newton iterate in every `update!`) on with `DomainError sqrt(-1.5e18)` in `eddfac!`. Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_c27/` (nodes 4 and 11). Instrumented scratch trees (env `C27DIAG`, not committed) print, per `update!`, the minimum of (r_{k+1} − r_k)/r_{k+1} of the iterate.

### Diagnosis
1. **The iterate has crossed zones; there is no geometry inconsistency.** `rp` (TitanCore.jl at 361e47e :889, now :904: `rp[l] = rn[k]`, `rp[l+1] = (rn[k] + rn[k+1])/2`) and the impact parameters `p` (361e47e :895-897, now :910-912: `p[j] = rp[j - ncor]`) are built from the same `rn` in the same sweep, so `rp[l+1]² − p[j]²` with p up to `rp[l]` (the tangent ray of `rp[l]`) is negative exactly when `rn[k+1] < rn[k]`, and nowhere else. The throw is the sqrt at 361e47e :905 (now :920). Same geometry in `eddfac_dual` (361e47e :1092, :1099) and `closure_sens_mt!` (:1266-1293); `closure_sens!` reuses `eddfac!`'s sweep; the MG closure has no geometry of its own: `mg_eddfac!` (PopIIIRun.jl:1223) calls the grey `eddfac!` once per group and `mg_eddfac_dual!` (MGRad.jl:547) calls `eddfac_dual`, so the one fix covers MG. Class (b).
2. **Newton history** (relaxation, BE; the zone of the minimum is always 139, the thin surface zone, converged Δr/r = 1.99e-4):

   | step | dt [s] | iterations | dmax by iteration (it 1, 2, 3, 6, 9, final) | min Δr/r of the first iterate | limiting rows |
   |---|---|---|---|---|---|
   | 24 | 351 | 12 | | 1.1e-5 | |
   | 25 | 526 | 13 | 0.167, 0.047, 0.200, 1.2e-3, 3.6e-6, 5.7e-10 | 6.0e-5 (zone 139) | it 1: ρ zone 94, u 81, T 140, E_r 140, F_r 140; it 3-5: ρ, E_r, T zone 140 (outer layer); r corrections ≤ 6e-3 (zone 85) |
   | 26 | 789 | it 1 only | 0.111 | **−3.2e-5** (zone 139) | it 1: r +8.6e-3 (zone 90), ρ −4.9e-2 (89), u 2.0 (87), E_r −0.11 (91), F_r +0.21 (140); interfaces 139, 140 move by +1.67e-3, +1.43e-3 of r |

   The converged state of step 25 has Δr/r = 1.99e-4 in zone 139; the first Newton iterate of step 26 (dt 1.5 × the previous) moves the two bounding interfaces by 1.67e-3 and 1.43e-3 of r, a differential 2.3e-4 r, more than the zone width: the zone is crossed by 3.2e-5 r. The step is a full linearised displacement, a CFL violation of a thin surface zone; the Newton iteration would return to an uncrossed state.
3. **Did the earlier commits converge to a different discrete solution, or avoid evaluating the closure at the bad iterate? The latter.** a7f37ef instrumented with the same hook (`runs/t_c27/a7.txt`): of 191 Newton attempts, 5 have crossed iterates (min Δr/r −7e-7 … −1.9e-4); three of them (dt 468, 701, 711 s, crossed already at iteration 1: −7e-7, −3.8e-5, −4.8e-6) converged in 9 iterations and were accepted, two (dt 1578, 789; crossed from iteration 6-7) hit the 25-iteration limit. With the lagged closure nothing evaluated the ray geometry at those iterates. The accepted solutions agree: tracks of f91d128 and of the fix at equal t (R [Rsun], log L, log Teff, T_c [K], ρ_c) t = 1 yr 2.2086 4.5177 4.71869 7.49088e7 109.426 / 2.2087 4.5179 4.71874 7.49089e7 109.426; t = 100 yr 2.2159 4.5443 4.72463 7.50131e7 109.694 / 2.2159 4.5443 4.72464 7.50131e7 109.694; t = 1000 yr 2.1806 4.5412 4.72735 7.59514e7 112.129 / 2.1806 4.5412 4.72735 7.59516e7 112.130; t = 2300 yr 2.1320 4.5341 4.73046 7.72631e7 115.549 / same (differences ≤ 3e-5 relative, the lag of f).

### Fix (class (b), no switch, no damping)
- `TitanCore._sqrtdom(x) = x < 0 ? x * NaN : sqrt(x)` at the ten ray-geometry sqrts of `eddfac!` (3), `eddfac_dual` (3) and `closure_sens_mt!` (4) (as `TDC._sqrtd`, Stage 4): a crossed iterate gives f, g, h = NaN, so the residual is non-finite and the Newton iteration rejects the iterate. Bit-identical to `sqrt` for x ≥ 0 and for NaN (first version `x >= 0 ? sqrt(x) : x*NaN` changed the sign bit of one NaN of the saved tstate, md5 of the S8 window; replaced).
- `TitanDriver.step!`: a non-finite `dmax` ends the attempt (the `iter <= niter` loop continued 25 iterations on NaN corrections before halving dt).
- **The retries need the state they restore.** With only the first change, step 26 failed all six attempts (dt 789 … 24.7 s): `reset!` (a faithful port of reset.f) restores the state arrays but leaves every derived and time-centred array (`r u d t xm xme rmu dvol er fr plf egr dplfdltn unom frnom`, the ray work arrays and `fedd`; 23 arrays, scan in the diagnostic run) as the failed iterate left them, and the first matgen of the retry reads them: NaN at iteration 1 of every retry. With the lagged closure the stale arrays of a finite failed iterate were wrong but finite (and f was not rewritten by `update!`). New `TitanCore.refresh!` (`_ghost_and_derived!(:update, …)` of the restored state: EOS, opacity, closure, time-centred arrays), routine `TD.ROUTINES[:refresh]` (no-op default, installed by `ProblemSetup.install_julia!`), called after `r(:reset)` in `TD.step!` (2 places) and `DampedNewton` (2 places). Not in `reset!`: TR-BDF2 follows its reset with `predict!`, which rebuilds the derived arrays, and putting the refresh in `reset!` changed zie1 S6_auto1 (40 steps, one Newton failure in the window; first DTERR line resid 1.3e-8 → 1.4e-8, snapshot md5 differs): the extra EOS/opacity evaluation is not idempotent for the NLOST warm start.
- Result: step 26 is rejected once (dt 789 → 394), then all steps are accepted; relaxed at step 77 (49 before: the exact closure rejects every first iterate that crosses a zone, so dt follows the surface zone's crossing time). `s5_run` MAXSTEPS=30 settings of the bisect: the relaxation and 80 evolution steps complete (157 steps, 354 s).

### s5_run end state against f91d128 (same settings, `MAXSTEPS=30`, the bisect's run)
| | f91d128 | fix (s5fix) |
|---|---|---|
| relaxation | relaxed at step 49 (t 4.564e4 s, max\|u\|/c_s 9.3e-4) | relaxed at step 77 (t 4.188e4 s, 9.9e-4) |
| state at t = 126.81 yr | R 2.2153 Rsun, log L 4.5450, log Teff 4.72485, T_c 7.50412e7 K, ρ_c 109.7665 | 2.2153, 4.54497, 4.72485, 7.50413e7, 109.7668 |
| ledger closure | 3.27e-7 (ends at step 79: peq failure, below) | 1.06e-6 over 80 evolution steps (157 steps, 354 s) |

### Not fixed here: the full-length test (class (c))
The full `s5_zams15` settings (`MAXSTEPS=600`) do not reach the ZAMS **at f91d128 either** (the earlier "passes" was the 30-step bisect run): f91d128 stops at step 118 (t = 2302 yr), the fix at step 340 (t = 5185 yr, R 2.0388 Rsun, log L 4.5209, log Teff 4.73687, T_c 8.0016e7 K), both with `robust_step!: 8 attempts failed` from `peq: grid extrapolation nonmonotonic after 6 attempts` in the outer envelope (first bad interface 137-142). The old state itself has a non-monotone exterior mass there: kb = 137: xmeo[137] = 2.373561289175e30 g < xmeo[138] = 2.373561289532e30 g (a zone mass of −3.6e20 g, −2 % of the zone) with dmdt 1.0e11 and −1.6e13 g/s: an accepted step left a negative zone mass in the Lagrangian mass coordinate (the same disease as the crossed radius, in `xme`), and the predictor then cannot build a monotone grid at any dt. It is independent of the closure and of this fix; log `runs/t_c27/tree4/lib/popiii/s5_zams_new2.log`. Needs its own task (the `im` row / `xmen` update of the thin surface zones: reject a Newton iterate with xme non-monotone as for r).

### Scope (short smoke, 40 steps, base 361e47e vs fix; `runs/t_c27/drv/{base,new}`)
| driver | 361e47e | fix |
|---|---|---|
| `val_op03_acc` (MAXSTEPS=40) | EXIT 0, step-25 row t 1.036 yr, R 34.84, Teff 6362 | EXIT 0, 1.021 yr, 34.90, 6361 (differs at step 1: dt of a retried step; the refresh) |
| `val_op03_henyey` | STOPPED at step 1 (convergence failure, err 54) | same (own Henyey solver, no TitanCore closure; pre-existing) |
| `val_const_mdot` (MAXSTEPS=40) | EXIT 0 | EXIT 0, csv byte-identical |
| `landmarks/lm01` | 6/6 PASS | 6/6 PASS (SUPC compression 6.48) |
| `optionA_full_verify` | 12/12 PASS | 12/12 PASS, csv identical |
`val_hii_breakout_rhd`, `lm02-08`, `gr_*` were not run (not in the C25 §45 list of ZAMS/accretion drivers that took the lagged path).

### Gates (grey and MG windows from the restart library; include path, one process per node 4 / 11, reference = a git archive of 361e47e)
| gate | 361e47e | s5fix | result |
|---|---|---|---|
| zie3 S8 50 steps, grey | snaps md5 79a68a90…, decompressed tstate md5 9669007472853bdc54757d1dc57780c3 (the grey reference), etot.log md5 da7748bf… | identical | bit-identical |
| zie3 fp3a1 40 steps, MGROUPS=4 | snaps md5 cea2ba9c7287e75d6b1fa82aba2bd68a, DTERR lines d5b81c77… | identical (6 Newton failures in the window, TR-BDF2 path unchanged) | bit-identical |
| zie1 S6_auto1 40 steps, grey (one Newton failure in the window) | snaps md5 44520565…, DTERR lines identical | identical | bit-identical |
| NKCHECK=2 grey at S6_auto1 (5 steps) | max 7.383 (w row, the known plateau), median 1.78e-6, rows > 1e-4: 104 | identical (every per-equation value) | no change |
| NKCHECK=2 MG at S6_auto1 | max 17.21 (w), median 1.74e-6, rows > 1e-4: 282 | identical | no change |
| `s5_run` (bisect settings) | dies at step 25 (8be1e57 and HEAD) | relaxes and completes 157 steps | fixed |
No gate file was edited. For C25/projects-41: s5_run (MAXSTEPS=30, relaxation + 30 evolution steps) is a usable smoke; the full `s5_zams15` fails at f91d128 as well (class (c) above), so it is not a regression gate until that is fixed.

## Stage 8c: positivity by design (29 Nov 2026, branch `posdesign` from s5fix e1a3666; task C28)

Tom: "Densities need to remain positive by design." Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_c28/` (nodes 4 and 11). Line numbers are of this branch.

### Inventory (what is positive by construction, rejected, or unprotected)
| unknown | where formed | production: ICEUL fixed Eulerian log grid, lgrid 2 (grey, MG) | lgrid 1, 3 (Lagrangian) | s5 star (lgrid 3, XMINT, GRIDEQ/peq) | moving mesh (GRIDEQ/GRIDVEL, `TC.GRIDMOVE`) |
|---|---|---|---|---|---|
| ρ, T, E_r | `TitanCore.update!` :317-319, x ← x ψ(δ), `posfac` :275 | by construction | by construction | by construction | by construction |
| ρ, T, E_r of the predictor | `predict!` :605 (`dvn > 0 &&` guard), carried over otherwise | inherits the old state | same | same | same |
| Δr = r_{k+1} − r_k | `update!` :311, r ← r(1 + δ) | not an unknown (row `rn − ro`, TitanResidFast :1703) | unprotected; the domain rejection is only the C27 NaN closure geometry (intermediate iterates) | unprotected (same) | unprotected (r an unknown, GRIDEQ rows divide by Δr) |
| Δm = x_me,k − x_me,k+1 | `update!` :312, x_me ← x_me(1 + δ) (sign-preserving, not monotone-preserving) | unknown; row `x_me,k−1 − x_me,k − ρΔV` (:1725), so Δm = ρΔV > 0 only at a solved row | unknown, same row | **frozen**: row = identity (`XMINT`, :1735), x_me = the predictor's `xmeo − dmdt·dt` (:570), so nothing ties it to ρΔV | as production |
| species x_s | `CPLH.update` | by construction (e^δ) | same | same | same |
| acceptance test | none before this stage. `NewtonKrylov.trial_ok` (r increasing, m decreasing, ρ, T, E_r, x_s > 0) is dead code (not called). `Trbdf2.bdf_old!` :230 checks only y*'s ρΔV > 0 | **new `TitanCore.posviol`** (below) | same | same | same |

### The s5_zams15 cause
- x_me is not an unknown in the s5 star: `TitanResidFast.jl:1735` replaces the mass row by the identity (fixed interior masses, `s4_star.jl:113`), so the Newton iteration cannot change it and its convergence test (`maxdel!`, relative corrections of r, x_me, ρ, T, E_r) never sees it. x_me at the new level is only the predictor's linear extrapolation `xmen = xmeo − dmdt·dtm` (`TitanCore.jl:570`, per-node cap EXTRAP_FRAC · min adjacent old width), with a dmdt that is itself `−(xmen − xmeo)/dt` of the previous step (`_ghost_and_derived!`): a self-sustaining, stale per-node rate. The per-node cap keeps one predicted zone ≥ 0.4 of its old width, but TR-BDF2's `y* = A y_γ − B y_n` (`Trbdf2.bdf_old!` :244, A = 1.707, B = 0.707) extrapolates a zone that lost > 59 % in the TR stage to a negative mass, and the next predictor starts from that non-monotone old state; `bdf_old!` checks only ρΔV of y*.
- Numbers (`posviol` on the C27 settings, the rejected attempts of one step, jstep 78, dt trials of 1e9 – 3.3e9 s ≈ 30 – 100 yr): zone 141, dt 9.6e8 s: x_me zone mass −6.57e21 g, ρΔV +4.13e21, old x_me zone mass 2.83e21; zone 137, dt 1.64e9 s: −2.02e22 vs ρΔV 2.13e22 (old 1.78e22); zone 131: −7.9e23 vs 2.5e23. x_me ≈ 2.37356e30 g sr⁻¹ there, so these differences are 3e-9 … 3e-7 of x_me: **the Newton measure CONV = 1e-8 on δx_me cannot see a thin zone's mass** (2.4e30 · 1e-8 = 2.4e22 g, the size of the zone masses themselves). The state is accepted; at step 340 (C27) the old state has x_me[137] < x_me[138] by 3.6e20 g and `peq` cannot build a monotone grid.
- ρΔV and r are positive and consistent (continuity row); the disease is confined to the frozen kinematic x_me.

### Implemented: the acceptance test (no switch)
- `TitanCore.posviol()` (:101): first zone of the converged new level with ρ, T or E_r ≤ 0, r_{k+1} ≤ r_k or x_me,k ≤ x_me,k+1; ρ, T, E_r are included although `posfac` guarantees them (the test is the single definition of a valid state).
- Called after the last (boost) iteration of every solve: `Trbdf2.newton0!` (every TR-BDF2 stage, `step_err!` too), `TitanDriver.step!` (via `posrej!`, new label `failed`: dt cut, `reset!` + C27's `refresh!`), `DampedNewton.step!`. A violation is a failed attempt: dt × TFAC and the state restored, exactly as a Newton failure. `TD.ROUTINES[:posviol]` defaults to a no-op (Fortran backend).
- Bit-identical wherever no state is violated (gates below).

### Result on s5_zams15 (MAXSTEPS=600)
With the test, the run stops EARLIER than at e1a3666: `STOPPED at step 116` (t = 534 yr, vs step 340, 5185 yr), `robust_step!: 8 attempts failed`, with a **different, undiagnosed failure**: non-finite r, ρ, T, E_r, F, u at the inner zones 4-11 after the failed attempts of one step (`t0` = 1.6866 on the log's time axis, 6 × 8 attempts down to dt ~ 1e-5 of the step, none of them a positivity rejection: only 9 attempts of the whole run were rejected by `posviol`, all `dm` in zones 131-142 at trial dt 1e9 – 3.3e9 s, each repaired by the dt cut). After the first rejection the trajectory differs from e1a3666 (different dt sequence), and the run reaches a state from which the inner Newton iteration fails; I did not trace it (it is not an outer-envelope x_me problem). So the acceptance test removes the accepted negative zone mass (the 9 states above would have been accepted at e1a3666) but does not by itself carry s5_zams15 to ZAMS; the structural fix (design 1) is the prerequisite for that comparison. s5_run with the bisect settings (MAXSTEPS=30): 107 steps instead of 157 (3 rejected attempts at the first dt growths), the state agrees with e1a3666 at equal t (t = 126.8 yr, interpolated: R 2.2152 vs 2.2153 Rsun, T_c 7.5041e7 vs 7.50413e7 K, ρ_c 109.77 vs 109.767).

### Design (not implemented: Tom decides)
1. **s5 (XMINT mode), cost ~40 lines, changes the s5 discrete solution only.** In a Lagrangian grid with u_rel = 0 the shell masses are fixed, so x_me = x_mtot − XMINT and dmdt ≡ 0 identically; set `xmen := xmtot − XMINT` in `predict!`/`bdf_old!` (they are then monotone by the construction of XMINT) and drop the stale per-node dmdt. This removes the only positivity hole of s5. It changes the dmdt terms of the momentum/energy rows (today a stale, non-zero rate), so s5 results move at the level of the dmdt effect; production (lgrid 2, no XMINT) is untouched.
2. **Production/fixed Eulerian grid and lgrid 1.** ρ is positive by construction and Δr is not an unknown, so only Δm = ρΔV is at risk and only through an unsolved mass row. By-construction form: unknown ln Δm_k (zone masses) with x_me by the cumulative sum from the outer boundary. Cost: x_me,k = x_me,b+1 + Σ_{j≥k} Δm_j makes the Jacobian columns of the x_me rows dense below the diagonal; the 5-diagonal band solver (`bandlu`, `Penta`) and the Ruiz/`sc` scaling and `weights` code 2 (`NewtonKrylov.jl:201`) assume the band, so this is a rewrite of the Jacobian assembly (~500+ lines, an AD-J·v-compatible dense lower-triangular column block or a Henyey-style m_k unknown with the gravity row rewritten). The cheaper equivalent: keep x_me, but add the mass row's own residual in zone-mass units to the convergence test (|R_im| ≤ conv · ρΔV): unsatisfiable at the central zones of the production mesh (zone mass 1e-17 of the cloud, ulp of x_me 4.5e20 vs the zone 4.5e20, docs XMZERO), so it needs the x_me zero point of ICEUL (`xmzero!`) and changes the iteration count: not bit-identical.
3. **Moving meshes (GRIDEQ/GRIDVEL).** ln Δr as the unknown (r by the cumulative sum from the centre): dense in the same way; the cheap form is the same acceptance test plus the C27 domain rejection of intermediate iterates.
4. **TIEFRAME reformulation (mass flux instead of m, docs §42.4).** Compatible with all three: the tie unknown is a flux at one interface, x_me stays the exterior mass; with design 1, dmdt ≡ 0 removes the s5 contribution of the stale rate to the tie (c5_dA k = 23425, the 1/Δt gain −dmdt·e_rb/c vanishes in s5 and is unchanged in production). A ln Δm unknown (design 2) would make the tie's dm/dt a difference of zone-mass unknowns and so keep the tie row banded. Checkpoint format: designs 1 and 3 add nothing (x_me recomputed); design 2 stores ln Δm (or recomputes it from x_me on restart, exact).

### Gates (one process per node 4 / 11, include path; reference = the C27 s5fix results at e1a3666 = 361e47e on these windows, `runs/t_c27/g`)
| gate | e1a3666 | posdesign | result |
|---|---|---|---|
| zie3 S8 50 steps, grey | snaps md5 79a68a909ee8ddaea6de43f3fbc8973f, etot.log da7748bf2a3ba222ce7d2178769d1b6e | identical | bit-identical |
| zie3 fp3a1 40 steps, MGROUPS=4 | snaps md5 cea2ba9c7287e75d6b1fa82aba2bd68a, perf.csv step/dt/Newton-failure columns | identical | bit-identical (no `posviol` rejection in the window) |
| NKCHECK=2 grey at S6_auto1, 5 steps | per-equation values | all `NKCHECK` lines identical (md5) | no change |
| NKCHECK=2 MG at S6_auto1, 5 steps | per-equation values | all `NKCHECK` lines identical (md5) | no change |
| `s5_run` bisect settings (MAXSTEPS=30) | relaxed at step 77, 157 steps, t = 126.8 yr: R 2.2153, T_c 7.50413e7, ρ_c 109.7668 | relaxed at step 77, 107 steps (3 rejected attempts), at equal t (interpolated) R 2.2152, T_c 7.5041e7, ρ_c 109.77 | agrees to ~1e-5 |
| `s5_zams15` MAXSTEPS=600 | stops at step 340 (peq nonmonotonic; negative x_me zone masses accepted earlier) | stops at step 116 (non-finite inner zones 4-11), 9 `dm` rejections | not a regression gate (failed before); see above |
| `lm01` | 6/6 PASS | 6/6 PASS | same |
| `optionA_full_verify` | 12/12, csv md5 1e585c2d… | 12/12, csv identical | same |
| `val_const_mdot` MAXSTEPS=40 | csv md5 637b4bdc… | identical | same |
| `val_op03_acc` MAXSTEPS=40 | step 25: t 1.021 yr, R 34.90, Teff 6361 | identical | same |

For projects-41 (not edited here): nothing changes in the existing gates; `s5_zams15` stays a known-failing test until design 1 is decided. A new cheap gate is the `posviol` count (0 in every production window above).


## Stage 8d: x_me of the s5 grid by construction, and the step-116 failure (29 Nov 2026, branch `posdesign`; task C29)

Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_c29/` (nodes 4 and 11). Line numbers are of this branch.

### Design 1 implemented: x_me of an XMINT grid is not a state variable
- **Definition.** x_me,k = x_mtot − XMINT[k], the relation of `update!` (`TitanCore.jl:410`, xmn = x_mtot − x_me) read the other way: the interior mass of every interface of a Lagrangian grid (lgrid 3, `XMINT`) never changes, so neither does the exterior mass. It is `TitanCore.xme_fixed!` (`TitanCore.jl:543`), used in three places: the predictor `predict!` (`:565`, `:595`: no linear or log extrapolation of x_me, no per-node dmdt cap), `Trbdf2.bdf_old!` and `Trbdf2.old_from!` (y* and the error-estimator combinations: x_me is no combination; the ghost interfaces take the new level's value), and `update!` (`:312`: x_me is not multiplied by 1 + δ, the identity row's tiny δ is no longer applied). Hence dm/dt = −(x_me,n − x_me,o)/Δt ≡ 0 exactly. The mass row stays the identity row of `TitanResidFast.jl:1735`. `XMINT` moved to `TitanDriver.XMINT` (`TitanDriver.jl:31`; `TitanResidFast.XMINT` is the same Ref) so that TitanCore and Trbdf2 can read it. x_me is monotone because XMINT is: the positivity hole of the s5 mass coordinate is closed by construction, not by a test. ~35 lines; the stale-rate branch is deleted.
- **The stale rate was real.** Old code, `s5_zams15` (relaxation, then evolution): max |x_me − (x_mtot − XMINT)| = 1.2e22 g sr⁻¹ at jstep 30, 1.9e24 g sr⁻¹ at jstep 78 (15 800 × the thinnest zone mass 1.2e20, x_me ≈ 2.4e33 g sr⁻¹ at the centre), max |dmdt| up to 9.5e18 g s⁻¹ sr⁻¹; at the start both are 0. The source is the identity row: the Newton correction of x_me is not exactly 0 (`TRACE`: im 1e-15 … 1e-8 relative per iteration), and the predictor then extrapolates the drift it made with the rate it made.
- The remaining s5-grid solution changes only by that dmdt term (momentum and energy rows).

### The step-116 failure: class (a), an inconsistency (fixed exactly)
- **What fails.** At evolution step 40 (printed step 117, jstep 78, dt ≈ 8.99e9 s) the first TR stage (dt 4.5e9 s) passes iteration 1 (dmax 7.5e-2); the update leaves the closure `fedd`, `geddr` (and `xim`, `xip`, `xmom0`, `xmom2`) NaN at the outer ghost interfaces 143–144: the C27 `_sqrtdom` closure of a crossed zone, so iteration 2 solves a NaN matrix (dx NaN everywhere) and the attempt fails. That is a non-physical iterate (class (b)) and the domain rejection is correct.
- **Why it never recovers.** Every retry (6 attempts × 8 dt cuts down to ~1e-5 of the step) is NaN at iteration 1. `scan` of all `JSTATE` arrays (`C29SCAN` diagnostic, not kept): after the restore and `predict!` of the retry the derived arrays `db` (zones 6–9), `dudr` (5–8) and the Jacobian blocks are still NaN, so `rhs`/`dn` are NaN in iteration 1 again. The failed iterate's derived state is not restored by `reset!`; C27 added `refresh!` after `reset!` in `TitanDriver.step!` and `DampedNewton.step!` and wrote "TR-BDF2 does not need it: its reset is followed by predict!". It does: `predict!` rebuilds only the peq-mode state. The non-finite `rn dn tn ern frn un` at zones 4–11 printed at the stop are the leftovers of that last attempt; the old arrays (`ro do to ero uo fro`) and `egn` are finite.
- **Fix.** `r(:refresh)` after `r(:reset)` in `Trbdf2.step!` (`Trbdf2.jl:319 :339 :348`), exactly what C27 did for `TitanDriver.step!` and `DampedNewton.step!`. It changes a trajectory only when a retry occurs.
- **Left open: `Trbdf2.step_err!` (the DTERR driver of production, resets at `:828 :887 :906`) has the same inconsistency** (a retry starts from the failed iterate's derived arrays; production's fixed mesh produces finite ones, so it recovers). Refreshing there too is the same exact fix but is **not bit-identical in production**: zie3 S8 50 steps with all six refreshes: snaps md5 afa79b1e… (reference 79a68a90…), etot.log differs from the first logged step (max relative difference of a column 2e-3, kinetic-energy column 1e-5 at the first step), same dt sequence and rejection counts (`fail 3888` at jstep 32019 in both), Newton residuals 2.8e-8 vs 2.9e-8: the same discrete solution to the Newton tolerance, a different iteration path. Not committed, since the gate is bit-identity; Tom decides (the run is `t_c29/outdated/s8_allrefresh`).
- **Not the dt cuts of `posviol`:** none of the failed attempts at step 116 is a positivity rejection (C28), the trace shows the NaN iterate above; the 9 `dm` rejections earlier in the run were each repaired by one dt cut and only changed the trajectory (stop at step 116 instead of the peq failure at step 340 of e1a3666).
- **Attribution.** (i) 4f2977a + refresh only (`newrf`): passes step 116, 600 evolution steps, t = 1.77e4 yr. (ii) design 1 + refresh (`s5_zams15`, MAXSTEPS=600): no stop, 600 evolution steps (677 steps), t = 2.18e4 yr, **0 `posviol` rejections** (counter `TD.POSREJ`, printed by `s5_run`), 274 TR-stage failures, `fail_bdf` 6.
- **Class (c), reported, not fixed:** (ii) does not reach ZAMS inside 600 steps: from step ~165 (t = 2.17e4 yr, R = 1.712 Rsun, X_c = 0.7487, L_nuc/L ~ 0.58, convective core appearing) dt falls from 15 yr to 0.05 – 0.3 yr and stays there (t advances ~5 yr in the last 420 steps) with ~4–12 Newton iterations per step; the Newton failures of the TR stage, not the positivity test, set dt. A separate diagnosis.

### Gates (include path, one process per node; references = C28 results)
| gate | reference (4f2977a = C28) | this commit | result |
|---|---|---|---|
| zie3 S8 50 steps, grey | snaps md5 79a68a909ee8ddaea6de43f3fbc8973f, etot.log da7748bf2a3ba222ce7d2178769d1b6e | identical | bit-identical |
| zie3 fp3a1 40 steps, MGROUPS=4 | snaps md5 cea2ba9c7287e75d6b1fa82aba2bd68a, perf.csv step/dt/failure columns | identical | bit-identical |
| NKCHECK=2 grey at S6_auto1, 5 steps | 79 NKCHECK lines, md5 f85bee0742ea | identical | no change |
| NKCHECK=2 MG at S6_auto1, 5 steps | 120 NKCHECK lines, md5 e38247d2097e | identical | no change |
| `s5_zams15` MAXSTEPS=600 | stops at step 116 (non-finite), 9 `dm` rejections | 600 evolution steps, no stop, t = 2.18e4 yr (not at ZAMS: class (c) above), **0 `posviol` rejections** | 0 dm violations; goal "to ZAMS" not met |
| `s5_run` bisect settings (MAXSTEPS=30) | e1a3666: R 2.2153, log L 4.54497, log Teff 4.72485, T_c 7.50413e7, ρ_c 109.7668 at t = 126.81 yr | 107 steps, no rejection; at t = 126.81 yr (interpolated) R 2.21525, log L 4.54489, log Teff 4.72484, T_c 7.50413e7, ρ_c 109.7667 | agrees to ≤ 2e-5 |
| `lm01` | 6/6 PASS | 6/6 PASS | same |
| `optionA_full_verify` | 12/12, csv md5 1e585c2d… | identical | same |
| `val_const_mdot` MAXSTEPS=40 | csv md5 637b4bdc… | identical | same |
| `val_op03_acc` MAXSTEPS=40 (XMINT driver) | step 25: t 1.021 yr, R 34.90, Teff 6361; step 40: t 1.620 yr, R 34.80, Teff 6366, T_c 1.4463e5 | step 25: t 0.993 yr, R 34.95, Teff 6360; step 40: t 1.448 yr, R 34.94, Teff 6362, T_c 1.4437e5 | **changed** (expected: an XMINT grid; step 1 identical; the old x_me drift fed spurious dm/dt into its momentum/energy rows; R moves 0.4 %, T_c 0.2 %, the adaptive dt sequence 10 % in t) |


## Stage 8f: refresh! after reset! in the DTERR driver `Trbdf2.step_err!` (29 Nov 2026, branch `rsfresh` = popiii-proto 9b47862 + posdesign a1d3b85; task C31)

Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_c31/` (nodes 2, 3, 4, 11). The merge of posdesign into 9b47862 was clean (no conflicts); B = the merge (f23660a), A = B + this change.

### Change
`r(:refresh)` after every `r(:reset)` in `Trbdf2.step_err!` (the same routine C27/C29 use): `Trbdf2.jl:829` (NWPROBE diagnostic: a retry-like trapezoidal attempt), `:888` (the testing backward-Euler retry, `o.be`) and `:907` (the retry after a rejected or failed attempt, the production path). The rewind `restore!` at `:885` restores the old-level arrays and is followed by `reset!` on both paths that continue. 3 lines.
Audit of all `reset!` calls of Trbdf2/TitanDriver/DampedNewton: `TitanDriver.jl:258 :279`, `DampedNewton.jl:111 :122 :128`, `Trbdf2.jl:320 :340 :349 :829 :888 :907` all have `r(:refresh)` directly after. The only `r(:reset)` without one is `StageCons.jl:346` (`zerostep`, a diagnostic that re-evaluates the residual after `NK.restore!`; not a production path, not changed). The phase3/5/6 check scripts call `TC.reset!` directly (single-routine parity checks, no Newton retry).

### The inconsistency, measured
Diagnostic (not kept; patch on a scratch copy, `t_c31/diag_tree`), grey zie3 S8, first rejected attempt (jstep 32014, retry dt 1.674e5 s): the state right after `reset!` (stale derived arrays) against the same state after `refresh!`.
- 51 arrays differ; max relative difference 1.24 (`u`; `urel` 1.18, `dmdt` 1.0 (9.7e23 absolute), `xkp`/`xke` 0.99, `dtau` 0.96, `unom`/`bri` 0.92, closure `chif`/`avchi` 0.92, `fr` 0.88, `xip` 0.76).
- First iteration of the retry (`predict!` then one `_newton_linear!`): without refresh the Newton step differs from the one with refresh by 0.279 (max |step| 1.635, 17 %); the true residual (TRUERES) is 1.225 stale vs 1.107 fresh (row 7, zone 298). The convergence measure of the first iteration agrees to 7 digits (3.966069, set by another row). With refresh the first residual is the fresh evaluation from the reset state by construction.
- Output: `t_c31/c31diag.txt`.

### Gates, A against B (B = f23660a)
| gate | B (before) | A (after, c6d99df) |
|---|---|---|
| zie3 S8 50 steps, tstate md5 | 4733d50f0b2dcd0b62d5736896159a83 (= GREY_REF_S8_MD5) | **73c3f9e6f673cc423f262128b1203b2b** |
| S8 50: dt median (first 50 steps of the 300-step run) / failures TR,BDF / Newton linear solves per step | 5.35e5 s / 6, 0 / 21.9 | 5.35e5 s / 6, 0 / 21.5 |
| S8 50: DTERR counters (rej_err, fail_newton) | 55, 3892 | 55, 3892 |
| S8 50: end T_c / T_eff / L_ph / r_ph | 1.214419e5 K / 4481.876 K / 1.369997e38 erg/s / 2.500166e13 cm | 1.214419e5 / 4481.876 / 1.369997e38 / 2.500166e13 |
| S8 50: max relative state difference A vs B | rho 2.6e-6, T 5.8e-7, u 3.1e-5, E_r 2.3e-6, F 1.4e-3 (thin zones), r 0 | |
| fp3a1 MGROUPS=4, 40 steps: dt median (MG_DT_REF 6.62e4) / failures TR,BDF / Newton solves per step | 6.623e4 s / 9, 0 / 43.9 | 6.623e4 s / 9, 0 / 38.2 |
| fp3a1 end T_c / T_eff / L_ph / r_ph | 1.15634e5 / 4379 / 2.555e37 / 1.0656e13 | 1.15636e5 / 4345 / 2.539e37 / 1.0656e13 |
| fp3a1 max relative state difference | T 0.26 (zone 113), rho 5.1e-2, E_r 7.3e-2: all in the photospheric ionisation front, zones 103-118 (T differs by > 1e-3 in 10 zones); r 0 | |
| S8 300 steps: dt median / failures TR,BDF / Newton solves per step / ETOTMON imb/thr | 4.81e5 s / 36, 0 / 24.22 / 6.93e-4 | 5.28e5 s / 34, 0 / 24.14 / 6.96e-4 |
| S8 300: end (step 32300) T_c / T_eff / L_ph / r_ph | 1.21543e5 / 4173 / 1.259e38 / 2.2958e13 | 1.21547e5 / 4023 / 1.168e38 / 2.2958e13 |
| S8 300: max relative state difference | rho 3.2e-3, T 0.147 (photosphere), r 0 | |
| S16_tdc 300 steps: dt median / failures TR,BDF / Newton solves per step / ETOTMON imb/thr | 130.9 s / 1, 49 / 13.62 / 5.65e-3 | 129.6 s / 0, 50 / 13.61 / 5.68e-3 |
| S16_tdc 300: end (step 65380) T_c / T_eff / L_ph / r_ph | 1.402667e8 / 4109.1 / 6.048e40 / 8.985e14 | 1.402667e8 / 4110.2 / 6.041e40 / 8.985e14 |
| S16_tdc 300: max relative state difference | rho 1.8e-3, T 4.7e-3 | |
| NKCHECK=2 grey, S6_auto1 (per-equation lines, 80) | md5 147f1849f896, total 2.998e-10 | identical |
| NKCHECK=2 MGROUPS=4, S6_auto1 (121 lines) | md5 39e7d4a98cfb, total 4.109e-7 | identical |
| restart gate (scripts/dev/restart_gate.sh) grey S8, MG fp3a1 | | 20/20, 20/20 (GATE6 PASS) |
| gates.sh (nodes 2,3,4,11, --ref f23660a) | | 1 PASS, 4 PASS, 5 PASS; 2 and 3 "STEPS DIFFER" by construction (production path changed; a different iteration path, the same discrete solution to the Newton tolerance) |
| `s5_zams15` MAXSTEPS=600 | | completes: 677 steps (77 relax), t = 2.1806e4 yr, X_c = 0.74870, R = 1.7113 Rsun, 274 TR failures, `posviol` none (as before: s5 uses `Trbdf2.step!`) |
| smoke tests | | `lm01` 6/6 PASS; `optionA_full_verify` 12/12, csv md5 1e585c2d… (as C29); `val_const_mdot` MAXSTEPS=40 csv md5 e172d059… (identical to B; it differs from C29's 637b4bdc…, so that change came with the 9b47862 merge, not this commit); `val_op03_acc` step 25: t 0.993 yr, R 34.95, Teff 6360 (identical to B and C29) |

### New references (projects-41)
`GREY_REF_S8_MD5` = **73c3f9e6f673cc423f262128b1203b2b** (S8 50 steps, decompressed tstate, rsfresh c6d99df). `MG_DT_REF` unchanged: 6.62e4 s (6.623e4, identical to B). `gates.sh`/`gates_summary.py` not edited.

### Reading
The retry of a failed or rejected attempt in production now starts from derived arrays consistent with the restored state. A and B are the same discrete solution to the Newton tolerance but different iteration paths: after 50 steps the primary variables agree to 1e-6..1e-5 (F 1.4e-3 in thin zones); in the 300-step windows and in the MG fp3a1 window the trajectories separate in the photospheric layer (T_eff 4023 vs 4173 K at S8 step 300, 4345 vs 4379 K for fp3a1), where the solution is stiff; dt medians, failure counts, Newton work and the energy ledger agree to 10 % or better. Neither is the "reference" solution of that layer.

## Stage 8g (diagnosis): s5 envelope E_r failures and tolerance sensitivity of the photosphere (30 Nov 2026, branch `diag32` = popiii-proto 7f8e6b5; task C32)

Diagnosis only, no production change. Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_c32/` (nodes 2, 3, 4, 11). Diagnostic hooks lived in scratch trees (`t_c32/tree_nk`: s5_run.jl with NewtonKrylov included + `C32DUMP` closure dump); nothing committed to julia/.

### Item 1: s5_zams15 (M=15, R0=2.2, CONV=1e-8, MAXSTEPS 200, TRACE=1 DTWHY=1; `t_c32/b1.txt`) before the convective core
- Reproduces C29 d1r.txt (same step lines). Evolution steps 78-115 converge (11-23 Newton iterations, tail contraction 0.18-0.40 per iteration, never quadratic). First failure at step 117 (dt 469 yr -> second stage, dt_stage 4.45e9 s): history of dmax 1.40, 0.79, 0.58, 0.12, 0.36, 1.53, NaN; at iteration 6 the corrections are id +1.53 (zone 139), it -1.22 (zone 139), ie -4 x it. A relative change dT/T < -1 makes T negative and the next EOS call returns NaN: a non-physical iterate. The same attempt at the full-step BE retry (dt 1.5e10 s) wanders (dmax 1.7-12, ie@137-139) for 25 iterations.
- Steps 117-157: of the failed attempts 23 NaN (domain), ~19 divergent/wandering (dmax 1-1e2, row E_r (= 4 x T) or rho at zones 138-139), the rest stagnation at dmax 1e-9..1e-6 on E_r zones 135-138 (the CONV=1e-8 noise floor). Every failure involves the outermost 6 zones; dt is cut to 300-600 yr (= 1e10 s: TR stage >= ~9e9 s fails about half of the time, < 8e9 s almost never).
- NKCHECK=2 (NK tree, restart at step 116, `chk.txt`): AD J v vs FD: E_r worst 1.2e-5 (zone 139), F_r 5.9e-5 (zone 136), rho 8e-9, u 1e-10, r 5e-13; T row 7.1e-3 at zone 122 (outside the envelope, flat in eps: a systematic 0.7 % AD-vs-FD difference in the gas-energy row of the interior layer, open). Band J_b against the true J: E_r rows <= 4.7e-6, but the F_r row of zone 135 differs by 0.36 (row probe: the columns r of zones 131-141 enter through the formal solution, the band has only zones 134-136 and those are off by 35 %). So the band Newton is inexact in the closure (CLOSJ off), the exact J v is consistent.
- The exact J v does not cure it: s5 with NKRYLOV=1 (restart, same window) fails as often (36 failed attempts in 25 steps vs 62 F + 20 NaN in 48 steps plain), NaN gone. CONV=1e-3 (restart): same divergences (22 NaN + 19 F in 35 steps vs 15 + 23 at 1e-8); only the noise-floor stagnations disappear. MFLOOR=1e-10 (surface zone 100x more massive): steps 80-114 clean (8-14 iterations), failures start at step 115 (t ~ 3.4e3 yr) in zone 140: the onset is in time, not tied to the thin top zone alone.
- Closure state (step 116, t = 3.54e3 yr, `dump.txt`), zones 135 -> 140: tau_zone 0.62, 0.42, 0.28, 0.18, 0.11, 0.15; tau from the surface 1.76, 1.14, 0.72, 0.44, 0.26, 0.15; mfp/dr 1.6 -> 9; f 0.335 -> 0.381; F/(cE) 0.16 -> 0.53; Rosseland chi 1.4 -> 0.9 cm2/g, Planck kappa_P 57 -> 104 cm2/g (kappa_P tau per zone ~9, E_r = aT^4 to 1e-4); T 6.1e4 -> 4.5e4 K; H_P/dr = 1.9-2.0 in all outer zones (dr/r 3e-4), dr = 3.4e7 cm. The zone thermal time is ~1e-2 s against dt 1e10 s: these zones are always in steady radiative equilibrium; the photosphere (tau = 2/3) sits in zones 137-138, i.e. in the He II / H ionization layer where kappa_P varies as ~T^-3 per zone.
- Classification: (c) with (b) as the mechanism, (a) as an aggravating factor. The step solves a steady, strongly non-convex atmosphere problem (opacity/ionization bump in the outermost 4 zones, 2 zones per pressure scale height); plain Newton without positivity-by-construction takes steps with dT/T < -1 and produces NaN; the band Jacobian lacks the nonlocal closure (linear convergence 0.2-0.4) but fixing that alone (NK) does not remove the failures. Not a resolution artefact proven: tau_zone < 1 and H_P/dr ~ 2 are marginal, the doubled-resolution test (N=200, NENV=120) did not relax in reasonable time and was stopped.
- Proposed fix (not applied): (1) unknowns T, rho, E_r in log form (a change of unknowns, positive by design, no clamp) so the iterate cannot leave the domain; (2) the exact closure Jacobian (CLOSJ) so the Newton contraction is quadratic; (3) then test whether dt is still capped at 1e10 s; if so a globalisation (trust region as in NKGLOB, already in production) in s5. Before it: check the T-row AD-vs-FD 0.7 % at zone 122.
- **Correction (coordinator, 30 Nov).** The mechanism above is wrong on one point: T cannot go negative. `update!` applies x ← x·posfac(δ) to ρ, T and E_r (TitanCore.jl:294, 317-319; posfac(δ) = 1+δ for δ ≥ -0.5, else 0.5·exp(2δ+1) > 0), so the iteration-6 correction it = -1.22 gives T × 0.12 (and ie = -4·it gives E_r × ~1e-4), not a negative T. ρ, T and E_r are therefore already positive by construction, and fix (1) (log unknowns) would change little. The NaN that follows comes from elsewhere; its source is open (candidates: the EOS/opacity at the 8x-cooled iterate, the closure geometry). What stands: steady-state zones (thermal time 1e-2 s vs dt 1e10 s), huge Newton corrections, linear contraction from the band Jacobian missing the nonlocal closure columns, NK alone not curing it, and the T-row AD-vs-FD defect 7e-3 at zone 122 (above the 1e-3 gate), which is to be fixed in any case.

### Item 2: tolerance sensitivity of the photospheric layer (rsfresh c6d99df = A, f23660a = B; `t_c32/c2`, CONV via env, `runC.sh` = C31's runB.sh with fixed images)
Grey S8, 300 steps from z19zie3S8; MG fp3a1, 40 steps (MGROUPS=4). CONV = the Newton tolerance, which is also the threshold of the true-residual convergence test (TRTOL = 1).

| CONV | S8-300 dT_eff (A-B) | dL_ph/L | max dT/T in the front | wall A / B [s] | Newton solves/step A / B | dt median A / B [s] | fail TR A / B |
|---|---|---|---|---|---|---|---|
| 1e-2 (C31) | 4023.0 - 4173.1 = -150.0 K | -7.2 % | 0.147 (zone 120) | 6117 / 6148 | 24.14 / 24.22 | 5.28e5 / 4.81e5 | 34 / 36 |
| 1e-3 | 4044.8 - 4047.8 = -3.0 K | -0.68 % | 0.0209 (zone 120) | 6758 / 6800 | 27.06 / 27.43 | 4.89e5 / 4.97e5 | 34 / 35 |
| 1e-4 | does not run (both trees): the first step is refused 60 times by the true-residual test (1460 refused, largest 1.7e4), "run ended: nothing" at jstep 32000 | | | | | | |

MG fp3a1 (40 steps): CONV 1e-2 (C31): T_eff 4345.1 (A) vs 4378.7 (B) = -33.7 K, L_ph -0.61 %, max dT/T 0.261 (zone 113), 2508 s (B). CONV 3e-3 and 1e-3: does not run in either tree (the window ends at step 2, "run ended: nothing"; true-residual test refuses 1622 convergences, largest 7.9e9): the MG window has a true-residual floor above 3e-3. r_ph is identical in all runs.

Conclusion: the S8 difference IS tolerance-limited: tightening CONV by 10 reduces the A-B T_eff difference 50-fold (150 K -> 3 K), L_ph 11-fold, max dT 7-fold (faster than proportional; both trees converge to T_eff = 4045 +- 3 K; the C31 spread of 4023-4173 K was mostly B's, a 3.6 % tolerance error of the photosphere at CONV 0.01, A being within 0.5 %). Recommendation: CONV = 1e-3 for the grey production runs (+11 % wall, +12 % Newton solves per step, dt and failures unchanged). Below ~3e-4 neither window runs because the true-residual test cannot be satisfied: residual floor of the formal-solution closure in thin zones (cf. Item 1, 1e-6 relative noise in f, h), not a Newton problem. MG at 1e-2 keeps a 34 K / 26 % front spread that cannot be reduced by CONV; there the front is sensitive to the path and its T_eff spread is ~35 K (0.8 %).

## Stage 8e: is the production mass row converged in each zone's own measure? (29 Nov 2026, branch `massnorm` from posdesign 4f2977a; task C30)

Question (Tom, 29 Nov): C28 found that the s5 test `CONV` on δx_me is relative to the total mass (1e-8 × 2.4e30 g = 2.4e22 g, a thin zone's own mass). On the production fixed Eulerian grid (lgrid 2, ICEUL, 100 zones, grey and MG), is Δm_k = x_me,k − x_me,k+1 equal to ρ_kΔV_k to a tolerance relative to ρ_kΔV_k at the accepted states? Runs: `/zpool/nvme/data/tabel_scratch/titan_popiii/runs/t_c30/` (nodes 2 and 3; trees `ref` = 4f2977a, `refd` = 4f2977a plus a read-only diagnostic hook `diag.patch`, a `TD.STAGE_HOOK` that reads xmen, dn, dvoln after every converged stage; not committed). Line numbers are of 4f2977a.

### Where convergence of x_me and of the mass row is judged
| what | where | measure |
|---|---|---|
| Newton convergence test (all three drivers) | `TitanCore.maxdel!` :142/:145 (`pick!(im, ni)`, `dmax = max(|dx[ir]|, |dx[im]|, |dx[id]|, |dx[it]|, |dx[ie]|)`), then `Trbdf2.newton0!` :181, `TitanDriver.step!` :240, `DampedNewton.step!` :74, :91 (`dmax ≤ CONV`) | `rhs[im,k]` is the correction δ of x_me,k in `x_me ← x_me(1+δ)` (`update!` :312), i.e. relative to the interface's own x_me (total exterior mass). CONV = 0.01 in the production runs (DTERR line) |
| true residual, the second condition of `newton0!` | `Trbdf2.newton0!` :187 (`TRUERES[][1] ≤ TRTOL·CONV`), `NewtonKrylov.trueres` :659-663 (`|sc[r]·R0[r]|` over the active rows) | row scale `sc` = 1/(largest band-Jacobian entry of the row), `NewtonKrylov.bandlu` :219. The mass row's largest entry is ∂R/∂δx_me = x_me,k (the unknown is relative), so |R_im|/|x_me|: again total-mass relative |
| Ruiz scaling | `BlockSolver.ruiz!` (called from `bandlu`) | equilibrates the matrix for the preconditioner only; the convergence test uses `sc` |
| GMRES norm weight of x_me | `NewtonKrylov.weights` :201 (code 2): `xmen/max(|xmen|, adjacent ρΔV)` | the same measure as the DTERR weight |
| DTERR error weight of x_me | `Trbdf2.wnorm` :669: `rhs[im,k]·xmen[k]/(rt·mz)`, `mz = max(|xmen|, ρΔV of the two adjacent zones)` | total-mass relative (`mz` is `|xmen|` wherever the zone is thinner than the exterior mass); the docstring at Trbdf2.jl:396 records that a zone-mass weight here is a Courant test (it held the accretion-shock state at Δt 1e5 s against 1.3e8 s) |

So the test is blind **by construction**: it accepts |R_im| up to CONV·|x_me,k|, a zone-relative error of CONV·|x_me|/ρΔV.

### Measured on real states (no production change)
At every converged stage (TR and BDF stages, rejected attempts included), over zones k of the new level: e = max_k |Δm_k − ρ_kΔV_k|/(ρ_kΔV_k), q = min_k Δm_k/(ρ_kΔV_k), range = max Δm/min Δm, blind = max_k max(|x_me,k|, |x_me,k+1|)/(ρ_kΔV_k) (the factor between the test's measure and the zone-relative one).

| window (CONV 0.01, 100 zones, `lines 128`) | stages (steps) | max e (where) | median e | min Δm/ρΔV | Δm range | blind factor | posviol rejections |
|---|---|---|---|---|---|---|---|
| grey zie3 S8, 50 steps | 100 (50) | 1.8e-9 (zone 120, step 32012, BDF) | 3.1e-12 | 1.000000000 | 4.6e9 | ≥ 2.3e4 (zone 124, first stage; 3-step probe) | 0 |
| MG fp3a1 (MGROUPS=4), 40 steps | 80 (40) | 1.8e-12 (zone 115, step 5753, BDF) | 8.0e-13 | 1.000000000 | 4.9e9 | 7.1e3 (zone 114; 3-step probe, 1.2e-12 max e) | 0 |
| grey zie1 S16 (late, 2.77e5 yr), 50 steps | 158 (50) | 7.2e-9 (zone 40, step 63368, BDF) | 7.2e-10 | 1.000000000 | 1.1e8 | 9.5e6 (zone 42, the ionisation front) | 0 |

### Answer
- The measure is blind by 4 to 7 orders of magnitude (blind factor up to 9.5e6 at the S16 front): CONV·blind = 9.5e4 would be a zone-relative error the test tolerates.
- **The accepted states do not use it.** Every accepted state has the mass row solved to the round-off floor of the difference x_me,k − x_me,k+1: max e / blind = 7.6e-16 in S16, about 7 ulp (e = blind × 2.2e-16 is the floor from forming a zone mass as a difference of two exterior masses; the centre-referenced x_me of `xmzero!` keeps that floor at 1e-9 even for the 1e8–1e9 Δm range of the mesh). The zone-relative error at every accepted state is ≤ 7.2e-9, 6 orders below CONV and 9 orders below 1; Δm_k/ρ_kΔV_k ≥ 1 − 1e-8 everywhere.
- **Why that is not luck.** On the fixed grid (lgrid 2: r is not an unknown, ΔV constant) the mass row is linear in x_me and linear in ρΔV; the Newton step solves the linearised row exactly, and the only nonlinearity is the update ρ ← ρ ψ(δρ) (`posfac`), which leaves a residual ρΔV·δρ²/2. The convergence test bounds |δρ| ≤ CONV on the last full step (`dmax` includes the ρ correction), and the boost iteration then repeats a full Newton step from the converged state, so the guaranteed zone-relative error is CONV²/2 = 5e-5 at worst, in practice the square of the last correction (≤ 1e-8 here). Δm > 0 at an accepted state thus follows from ρΔV > 0 (positive by construction, `update!` :317) with a margin of 4 to 9 orders of magnitude. In s5 (XMINT mode) none of this holds because the mass row is the identity there (`TitanResidFast.jl:1735`): that is the C28 cause, and the structural fix for it is design 1 of Stage 8c, not a change of the production convergence measure.
- **Decision: no code change.** A zone-relative weight in `maxdel!`, `trueres` and `Trbdf2.wnorm` would be non-binding at every accepted state above (e ≤ 7.2e-9 against CONV = 0.01), would add Newton iterations only where a predictor error in x_me (a physical mass flux through a fixed interface, not a convergence failure) exceeds CONV of a zone, and in the DTERR weight would be the Courant limit that Trbdf2.jl:396 records (Δt 1e5 s against 1.3e8 s). No gate run was needed for an unchanged tree: the production solution is untouched. If Tom still wants the zone-relative measure (for example as insurance against a future mesh with a smaller floor), the form is a weight on the mass row only (δΔm_k = x_k δ_k − x_{k+1} δ_{k+1} against ρ_kΔV_k in `maxdel!`/`wnorm`, row scale ρΔV in `bandlu` for code 2), and it must be gated for dt and iteration counts since it is the one change here that can alter the production trajectory.
- New cheap monitor (not committed, `diag.patch`): `max_k |Δm_k − ρ_kΔV_k|/(ρ_kΔV_k)` at every converged stage; any value above 1e-6 would mean the argument above fails.
